{-# LANGUAGE LambdaCase #-}
-- | The HUGR backend (`QPP.Hurg`).
--
--   `toTket` returns a circuit, which is compared with the old one by its
--   matrix. The text of `showHugr` is read back here by a small interpreter,
--   with its own table of what Tket's operations are, and the probabilities of
--   its results are compared with those of the QPP program.
--
--   This needs none of Quantinuum's tools. If the environment variable
--   HUGR_PYTHON names a Python that has them, programs are also compiled and run
--   in their simulator, by @test/hurg.py@:
--
--   >  HUGR_PYTHON=/path/to/venv/bin/python cabal run HurgTest
module Main where

import QPP
import QPP.Hurg
import qualified QPP.QCirc as QC
import qualified QPP.Semantics.Statevector as SV
import QPP.Semantics.Matrix (CMat)
import Programs.QFT (qft)
import Programs.QuantumAdder (addConstant, addRegister, phaseAdd)
import Programs.RepeaterProtocol (repeater, teleport)

import Control.Exception (ErrorCall, evaluate, finally, try)
import Data.Foldable (toList)
import Data.List (foldl', isInfixOf, isPrefixOf, partition, sort, stripPrefix, tails)
import qualified Data.Map.Strict as M
import Data.Maybe (fromMaybe, isJust)
import qualified Data.Set as S
import Numeric.LinearAlgebra (kronecker, norm_2)
import System.Directory (getTemporaryDirectory, removeFile)
import System.Environment (lookupEnv)
import System.IO (hClose, hPutStr, openTempFile)
import System.Process (readProcess)

import Test.Tasty
import Test.Tasty.HUnit
import Test.Tasty.QuickCheck

import Generators
import HurgApplications

--------------------------------------------------------------------------------
-- toTket
--------------------------------------------------------------------------------

-- | From ancillas in |0⟩, the new circuit applies the old operator, with its
--   global phase, and leaves the ancillas in |0⟩.
sameOperator :: QC.QCirc -> Property
sameOperator old = counterexample (QC.showQCirc new) $
    SV.applyOp (QC.toQOp new) (withAncillas (identCMat (2 ^ n))) ~~ withAncillas (SV.applyOp (QC.toQOp old) (identCMat (2 ^ n)))
  where
    new = toTket old
    n   = QC.circ_qubits old
    withAncillas m = m `kronecker` SV.ket (replicate (QC.circ_qubits new - n) 0) :: CMat

onlyTket :: QOp -> Property
onlyTket op = conjoin
  [ counterexample (show g) (ok g) | QC.Gate g _ <- QC.circ_gates (toTket (QC.fromQOp op)) ]
  where
    ok (Phase _)   = True
    ok (Permute _) = True
    ok g           = isJust (tketGate g)

-- | Operators that `RandomQOp` seldom or never makes: many controls, and
--   rotations about axes that are not Pauli strings.
newtype Hard = Hard QOp
instance Show Hard where show (Hard op) = showOp op
instance Arbitrary Hard where
  arbitrary = do
    core <- oneof
      [ elements [X, Y, Z, H, SX]
      , Phase <$> genRat
      , R <$> axis <*> genRat
      , choose (2, 3) >>= fmap Permute . genPermutation
      , choose (1, 3) >>= diagonal
      , liftA2 DirectSum (R Z <$> genRat) (R X <$> genRat) ]
    k <- choose (0, 5 - op_qubits core)
    pure (Hard (iterate C core !! k))
    where
      diagonal n = if n == 0 then Phase <$> genRat else liftA2 DirectSum (diagonal (n - 1)) (diagonal (n - 1 :: Int))
      axis = oneof
        [ choose (1, 4) >>= genPauli
        , elements [ H, H ⊗ X, Z ⊗ H ⊗ Y, Permute [1,0], Permute [1,0] ⊗ X, C X, C Z, X ⊕ Z, Phase 1 ⊗ Y
                   , Adjoint SX ∘ (Z ∘ SX), Id 1, R Y 1 ∘ Phase (1/2) ⊗ I ] ]

-- | A circuit in which gates are undone by later ones, so that the two may lose a
--   control. Between them are more such pairs, and gates that may prevent it.
newtype Undone = Undone QC.QCirc
instance Show Undone where show (Undone circuit) = QC.showQCirc circuit
instance Arbitrary Undone where
  arbitrary = do
    n <- choose (2, 4)
    Undone . QC.QCirc n <$> gates n (4 :: Int)
    where
      gates n pairs = if pairs == 0 then few n else do
        gate@(QC.Gate g ws) <- gateOn n
        (front, middle, back) <- (,,) <$> few n <*> few n <*> few n
        inside <- gates n (pairs - 1)
        pure (front ++ [gate] ++ middle ++ inside ++ [QC.Gate (dagger g) ws] ++ back)
      few n = frequency [ (3, pure []), (1, pure <$> gateOn n) ]
      gateOn n = do
        g  <- elements ([ X, Z, H, SX, R Y (1/3), Phase (1/4), Phase 1 ] ++ [ Permute [1,0] | n > 2 ])
        k  <- choose (if g == X then 0 else 1, n - op_qubits g)
        ws <- frequency [ (3, (0 :) <$> shuffle [1 .. n-1]), (1, shuffle [0 .. n-1]) ]
        pure (QC.Gate (iterate C g !! k) (take (k + op_qubits g) ws))
  shrink (Undone (QC.QCirc n gs)) = [ Undone (QC.QCirc n (take i gs ++ drop (i+1) gs)) | i <- [0 .. length gs - 1] ]

-- | The number of native two-qubit gates that a circuit takes. A Toffoli gate
--   takes five.
nativeGates :: QC.QCirc -> Int
nativeGates c = sum [ [0, 0, 1, 5] !! length ws | QC.Gate g ws <- QC.circ_gates (toTket c), isJust (tketGate g) ]

-- | A diagonal operator on n wires: the product of up to eight phases e^{iπt},
--   each of them for the values of the wires on which a set of wires is all 1,
--   or has an odd number of 1s.
data Phases = Phases Nat [(Condition, [QC.Wire], Rational)] deriving Show
data Condition = All | Odd deriving (Eq, Show)

instance Arbitrary Phases where
  arbitrary = do
    n <- choose (3, 5)
    m <- choose (1, 8)
    Phases n <$> vectorOf m ((,,) <$> elements [All, All, Odd] <*> (choose (1, 3) >>= \k -> take k <$> shuffle [0 .. n-1]) <*> genRat)
  shrink (Phases n ts) = [ Phases n (take i ts ++ drop (i+1) ts) | i <- [0 .. length ts - 1] ]

-- | One gate for each phase, and one gate for all of them.
apart, together :: Phases -> QC.QCirc
apart (Phases n ts) = QC.QCirc n (concatMap gates ts)
  where
    gates (All, ws, t) = [QC.Gate (iterate C (Phase t) !! length ws) ws]
    gates (Odd, ws, t) = [QC.Gate (Phase (t/2)) [], QC.Gate (R (foldr1 (⊗) (map (const Z) ws)) t) ws]
together (Phases n ts) = QC.QCirc n [QC.Gate (select []) [0 .. n-1]]
  where
    select bits | length bits == n = Phase (sum [ t | (c, ws, t) <- ts, holds c [ bits !! w | w <- ws ] ])
                | otherwise        = select (bits ++ [False]) ⊕ select (bits ++ [True])
    holds All bs = and bs
    holds Odd bs = odd (length (filter id bs))

--------------------------------------------------------------------------------
-- Reading HUGR
--------------------------------------------------------------------------------

-- | An operation with its arguments, the names of its inputs, and those of its
--   outputs.
data Node = Node String [String] [String] deriving Show

-- | The nodes of a HUGR text. The order of the lines has no meaning: a node runs
--   after those that make its inputs and those that an order puts before it. Of
--   the runs that this allows, the one here allocates each qubit as early as
--   possible, so it needs the most qubits.
readNodes :: String -> [Node]
readNodes text = go S.empty S.empty (allocations ++ others)
  where
    (allocations, others) = partition isAllocation
      [ parse rest | line <- lines text, Just rest <- [stripPrefix "    ((" line] ]
    isAllocation (Node name _ _, _) = name == "tket.quantum.QAlloc"
    orders = [ (a, b) | line <- lines text, Just rest <- [stripPrefix "    (meta (core.order_hint.order " line]
                      , [a, b] <- [words (takeWhile (/= ')') rest)] ]

    go _ _ [] = []
    go made ran waiting = case break ready waiting of
      (earlier, (n@(Node _ _ outs), key) : more) ->
        n : go (foldr S.insert made outs) (foldr S.insert ran key) (earlier ++ more)
      _ -> error "HUGR text: a cycle, or an input that no node makes"
      where ready (Node _ ins _, key) = all (`S.member` made) ins && and [ a `S.member` ran | (a, b) <- orders, [b] == key ]

    parse s = let (name, s1) = splitAtText ") [" s
                  (ins,  s2) = splitAtText "] [" s1
                  (outs, s3) = splitAtText "]" s2
                  keys       = [ takeWhile (/= ')') rest | t <- tails s3, Just rest <- [stripPrefix "core.order_hint.key " t] ]
              in (Node name (words ins) (words outs), keys)

-- | The number of qubits that the text says it needs.
expectedQubits :: String -> Int
expectedQubits text = read (takeWhile (/= '"') (snd (splitAtText "expected_qubits\" \"" text)))

splitAtText :: String -> String -> (String, String)
splitAtText end = go
  where
    go s | Just rest <- stripPrefix end s = ("", rest)
    go (c : s) = let (a, b) = go s in (c : a, b)
    go ""      = error ("HUGR text: expected " ++ show end)

-- | The matrices that Tket documents for its gates, global phases included.
tketMatrix :: String -> [Rational] -> Maybe QOp
tketMatrix name angles = case (name, angles) of
  ("X", [])    -> Just X
  ("Y", [])    -> Just Y
  ("Z", [])    -> Just Z
  ("H", [])    -> Just H
  ("S", [])    -> Just (C (Phase (1/2)))
  ("Sdg", [])  -> Just (C (Phase (-1/2)))
  ("T", [])    -> Just (C (Phase (1/4)))
  ("Tdg", [])  -> Just (C (Phase (-1/4)))
  ("V", [])    -> Just SX
  ("Rx", [t])  -> Just (R X t)
  ("Ry", [t])  -> Just (R Y t)
  ("Rz", [t])  -> Just (R Z t)
  ("CX", [])   -> Just (C X)
  ("CY", [])   -> Just (C Y)
  ("CZ", [])   -> Just (C Z)
  ("CRz", [t]) -> Just (C (R Z t))
  ("Toffoli", []) -> Just (C (C X))
  _            -> Nothing

-- | What the interpreter knows: the qubit, angle or bit behind each name, the
--   number of qubits allocated so far, and the steps and results so far, latest first.
data Reader = Reader
  { qubitOf :: M.Map String Nat, angleOf :: M.Map String Rational, bitOf :: M.Map String Int
  , allocated :: Nat, steps :: [Nat -> Step], measured :: Int, results :: [(String, Int)] }

-- | The program in a HUGR text, on qubits that are never reused, and for each
--   result its name and the number of its measurement. A qubit that is used
--   twice, or not freed, is an error.
readHugr :: String -> (Program, [(String, Int)])
readHugr text
  | not (M.null (qubitOf end)) = error ("qubits not freed: " ++ show (M.keys (qubitOf end)))
  | most > expectedQubits text = error (show most ++ " qubits at a time, and not " ++ show (expectedQubits text))
  | otherwise = (Initialize [0 .. n-1] (replicate n 0) : reverse (map ($ n) (steps end)), results end)
  where
    states = scanl run (Reader M.empty M.empty M.empty 0 [] 0 []) (readNodes text)
    end    = last states
    most   = maximum (map (M.size . qubitOf) states)
    n      = max 1 (allocated end)

    run r (Node name ins outs)
      | Just gate <- stripPrefix "tket.quantum." name = quantum r gate ins outs
      | Just rest <- stripPrefix "tket.result.result_bool \"" name =
          r { results = (takeWhile (/= '"') rest, bitOf r M.! head ins) : results r }
      | name == "tket.measurement.Read" = r { bitOf = M.insert (head outs) (bitOf r M.! head ins) (bitOf r) }
      | "core.load_const" `isPrefixOf` name =
          r { angleOf = M.insert (head outs) (angleIn name) (angleOf r) }
      | otherwise = error ("unknown operation " ++ name)

    quantum r gate ins outs = case (gate, outs) of
      ("QAlloc", [q]) -> r { qubitOf = M.insert q (allocated r) (qubitOf r), allocated = allocated r + 1 }
      ("QFree", [])   -> used
      ("Reset", [q])  -> (give [q]) { steps = const (Initialize ws [0]) : steps r }
      ("Measure", [q, b])  -> measure b (give [q])
      ("MeasureFree", [b]) -> measure b used
      _ | Just op <- tketMatrix gate angles, length ws == length outs ->
            (give outs) { steps = (\k -> Unitary (QC.toQOp (QC.QCirc k [QC.Gate op ws]))) : steps r }
        | otherwise -> error ("wrong use of " ++ gate)
      where
        angles  = [ a | i <- ins, Just a <- [M.lookup i (angleOf r)] ]
        qs      = [ i | i <- ins, i `M.notMember` angleOf r ]
        ws      = [ fromMaybe (error ("no qubit " ++ q)) (M.lookup q (qubitOf r)) | q <- qs ]
        used    = r { qubitOf = foldr M.delete (qubitOf r) qs }
        give as = r { qubitOf = M.fromList (zip as ws) `M.union` qubitOf used }
        measure b s = s { steps = const (Measure ws) : steps r, measured = measured r + 1
                        , bitOf = M.insert b (measured r) (bitOf r) }

    angleIn name = toRational (read (takeWhile (/= '}') (snd (splitAtText "half_turns\\\":" name))) :: Double)

-- | The probability of each list of outcomes, from the state |0…0⟩ of n qubits.
probabilities :: Nat -> Program -> M.Map Outcomes Double
probabilities n prog =
  M.filter (> 1e-9) (M.fromListWith (+) [ (os, norm_2 ψ ^ (2 :: Int)) | (os, ψ) <- foldl' step start prog ])
  where
    start = [([], SV.ket (replicate n 0))]
    step branches s = [ b | (os, ψ) <- branches, b@(_, φ) <- branch os ψ s, norm_2 φ > 1e-7 ]
    branch os ψ s = case s of
      Unitary op       -> [(os, SV.applyOp op ψ)]
      Measure ks       -> foldr (\k bs -> [ (c : cs, project k c φ) | (cs, φ) <- bs, c <- [0, 1] ]) [(os, ψ)] ks
      Initialize ks vs -> [ (os, φ) | φ <- foldl' (\φs (k, v) -> concatMap (set k v) φs) [ψ] (zip ks vs) ]
    project k c ψ = SV.runOp (SV.measureProjection n k c) ψ
    set k v ψ = [ project k v ψ, SV.applyOp (k <@ X @> (n-k-1)) (project k (v + 1) ψ) ]

-- | The results of the written program have the probabilities of `evalProg`'s
--   outcomes, where @c[i]@ is @outcomes !! i@.
sameResults :: Program -> Property
sameResults prog = counterexample (showProgram prog ++ "\n" ++ text) $
    counterexample (show expected ++ "\n" ++ show actual) $
      M.keysSet expected == M.keysSet actual
        .&&. conjoin [ abs (p - actual M.! os) < 1e-6 | (os, p) <- M.toList expected ]
  where
    text              = showHugr prog
    (program, named)  = readHugr text
    expected          = probabilities (prog_qubits prog) prog
    actual            = M.mapKeysWith (+) register (probabilities (prog_qubits program) program)
    register outcomes = [ reverse outcomes !! (M.fromList named M.! ("c[" ++ show i ++ "]"))
                        | i <- [0 .. length named - 1] ]

-- | The program and its HUGR text give the answer of the theory.
rightAnswer :: Application -> Property
rightAnswer (Application _ prog expected) = sameResults prog .&&.
    counterexample (show expected ++ "\n" ++ show actual) (conjoin
      [ abs (M.findWithDefault 0 os expected - M.findWithDefault 0 os actual) < 1e-6
      | os <- M.keys (expected `M.union` actual) ])
  where actual = latest expected (probabilities (prog_qubits prog) prog)

-- | Add up what has the same latest outcomes, as many as the answer has.
latest :: Num a => M.Map Outcomes Double -> M.Map Outcomes a -> M.Map Outcomes a
latest expected = M.mapKeysWith (+) (take (length (fst (M.findMin expected))))

newtype RandomProgram = RandomProgram Program
instance Show RandomProgram where show (RandomProgram p) = showProgram p
instance Arbitrary RandomProgram where
  arbitrary = do
    n     <- choose (1, 3)
    m     <- choose (0, 4)
    let unitary = Unitary <$> (choose (0, 3) >>= genQOpAt n)
        some    = shuffle [0 .. n-1] >>= \ks -> choose (1, n) >>= \k -> pure (take k ks)
    middle <- vectorOf m $ oneof
      [ unitary, Measure <$> some, some >>= \ks -> Initialize ks <$> vectorOf (length ks) arbitrary ]
    u     <- unitary
    pure (RandomProgram (middle ++ [u, Measure [0 .. n-1]]))
  shrink (RandomProgram p) =
    [ RandomProgram q | i <- [0 .. length p - 2], let q = take i p ++ drop (i + 1) p ]
    ++ [ RandomProgram (take i p ++ [Unitary u] ++ drop (i + 1) p)
       | (i, Unitary op) <- zip [0 ..] p, u <- shrinkQOp (op_qubits op) op ]

--------------------------------------------------------------------------------
-- Fixed cases
--------------------------------------------------------------------------------

gatesOf :: QOp -> [(QOp, [QC.Wire])]
gatesOf op = [ (g, ws) | QC.Gate g ws <- QC.circ_gates (toTket (QC.fromQOp op)) ]

fixedGates :: TestTree
fixedGates = testGroup "Gates of fixed operators"
  [ testCase "a gate that Tket has stays as it is" $
      [ (name, gatesOf g) | (name, g) <- tketGates ] @?= [ (name, [(g, [0 .. op_qubits g - 1])]) | (name, g) <- tketGates ]
  , testCase "the names of Tket's gates" $
      [ fst <$> tketGate g | (_, g) <- tketGates ] @?= [ Just name | (name, _) <- tketGates ]
  , testCase "a phase gate is a rotation and a global phase" $
      gatesOf (C (Phase (1/4))) @?= [(Phase (1/8), []), (R Z (1/4), [0])]
  , testCase "a controlled phase takes one two-qubit gate" $
      gatesOf (C (C (Phase (1/4)))) @?= [(Phase (1/16), []), (R Z (1/8), [0]), (C (R Z (1/4)), [0,1])]
  , testCase "a rotation about Z ⊗ Z takes one two-qubit gate" $
      gatesOf (R (Z ⊗ Z) (1/3)) @?= [(C (R Z (-2/3)), [0,1]), (R Z (1/3), [1])]
  , testCase "a controlled swap" $
      gatesOf (C (Permute [1,0])) @?= [(C X, [2,1]), (C (C X), [0,1,2]), (C X, [2,1])]
  , testCase "a control on an adder is a control on its phases" $
      gatesOf (C (addConstant 4 5)) @?= gatesOf ((1 <@ adj (qft 4)) ∘ C (phaseAdd [1 .. 4] 5) ∘ (1 <@ qft 4))
  , testCase "a control stays if a gate in between acts without it" $
      gatesOf (C X ∘ (I ⊗ H) ∘ C X) @?= [(C X, [0,1]), (H, [1]), (C X, [0,1])]
  , testCase "a control on the sum of two registers takes no Toffoli gate and no ancilla" $
      [ (nativeGates c, QC.circ_qubits (toTket c)) | n <- [2 .. 5], let c = QC.fromQOp (C (addRegister n n)) ]
        @?= [ (2*n*n + 3*n, 2*n + 1) | n <- [2 .. 5] ]
  , testCase "a control on rotations about Z ⊗ Z ⊗ Z ⊗ Z and Z ⊗ Z" $
      nativeGates (QC.fromQOp (C (R (Z ⊗ Z ⊗ Z ⊗ Z) (1/8) ∘ R (Z ⊗ Z ⊗ I ⊗ I) (1/8)))) @?= 16
  , testCase "controls take 2k-3 Toffoli gates and k-2 ancillas" $
      [ (length (gatesOf op), QC.circ_qubits (toTket (QC.fromQOp op)) - op_qubits op)
      | k <- [2 .. 6], let op = iterate C X !! k ] @?= [ (2*k-3, k-2) | k <- [2 .. 6] ]
  ]

bell :: Program
bell = [Unitary (C X ∘ (H ⊗ I)), Measure [0,1]]

-- | An operator between turns of each qubit, so that its phases show in the outcomes.
turned :: QOp -> Program
turned op = [Unitary (turns X), Unitary op, Unitary (turns Y), Measure [0 .. n-1]]
  where n       = op_qubits op
        turns a = foldr (⊗) One [ R a (1/3 + fromIntegral j / 7) | j <- [1 .. n] ]

-- | The gates of `tketGate`, by name.
tketGates :: [(String, QOp)]
tketGates =
  [ ("X", X), ("Y", Y), ("Z", Z), ("H", H), ("V", SX), ("T", R Z (1/4)), ("S", R Z (1/2)), ("Sdg", R Z (-1/2))
  , ("Tdg", R Z (-1/4)), ("Rx", R X (1/3)), ("Ry", R Y (1/3)), ("Rz", R Z (1/3)), ("CX", C X), ("CY", C Y)
  , ("CZ", C Z), ("CRz", C (R Z (1/3))), ("Toffoli", C (C X)) ]

examples :: [(String, Program)]
examples =
  [ ("Bell pair", bell)
  , ("each gate of Tket", concat [ init (turned (g @> (3 - op_qubits g))) | (_, g) <- tketGates ] ++ [Measure [0 .. 2]])
  , ("teleportation", Unitary (R Y (1/3) ⊗ (C X ∘ (H ⊗ I))) : teleport 3 0 1 2
                      ++ [Unitary (Id 2 ⊗ R Y (1/5)), Measure [2]])
  , ("preparation after a measurement", [Unitary H, Measure [0], Initialize [0] [1], Measure [0]])
  , ("no measurement", [Unitary H])
  , ("repeater", repeater 6 [0,2,4] [1,3,5] ++ [Unitary (R Y (1/3) ⊗ Id 4 ⊗ R Y (1/5)), Measure [0,5]])
  , ("Fourier transform", turned (qft 4))
  , ("adder", [Initialize [0 .. 4] [1,0,1,1,0], Unitary (addRegister 2 3 ∘ (I ⊗ H ⊗ Id 3)), Measure [0 .. 4]])
  ]

fixedPrograms :: TestTree
fixedPrograms = testGroup "Fixed programs"
  [ testCase "the text of a Bell pair" $ showHugr bell @?= "HUGRiHJv)@[]" ++ unlines
      [ "(hugr 0)"
      , ""
      , "(mod)"
      , ""
      , "(define-func private _main (core.fn [] [])"
      , "  (meta (core.title \"main\"))"
      , "  (meta core.entrypoint)"
      , "  (meta (compat.meta_json \"tket.hint.expected_qubits\" \"2\"))"
      , "  (dfg [] [] (signature (core.fn [] []))"
      , "    (meta (core.order_hint.output_key 0))"
      , "    (meta (core.order_hint.order 14 0))"
      , "    (meta (core.order_hint.order 19 0))"
      , "    ((tket.quantum.QAlloc) [] [%1] (signature (core.fn [] [prelude.qubit])))"
      , "    ((tket.quantum.H) [%1] [%3] (signature (core.fn [prelude.qubit] [prelude.qubit])))"
      , "    ((tket.quantum.QAlloc) [] [%5] (signature (core.fn [] [prelude.qubit])))"
      , "    ((tket.quantum.CX) [%3 %5] [%7 %8] (signature (core.fn [prelude.qubit prelude.qubit] [prelude.qubit prelude.qubit])))"
      , "    ((tket.quantum.MeasureFree) [%8] [%11] (signature (core.fn [prelude.qubit] [tket.measurement.Measurement])))"
      , "    ((tket.measurement.Read) [%11] [%10] (signature (core.fn [tket.measurement.Measurement] [(core.adt [[] []])])))"
      , "    ((tket.result.result_bool \"c[1]\") [%10] [] (signature (core.fn [(core.adt [[] []])] [])) (meta (core.order_hint.key 14)))"
      , "    ((tket.quantum.MeasureFree) [%7] [%16] (signature (core.fn [prelude.qubit] [tket.measurement.Measurement])))"
      , "    ((tket.measurement.Read) [%16] [%15] (signature (core.fn [tket.measurement.Measurement] [(core.adt [[] []])])))"
      , "    ((tket.result.result_bool \"c[0]\") [%15] [] (signature (core.fn [(core.adt [[] []])] [])) (meta (core.order_hint.key 19)))"
      , "  ))"
      ]
  , testGroup "the results of evalProg" [ testProperty name $ once (sameResults prog) | (name, prog) <- examples ]
  , testCase "a permutation takes no operation" $
      operations [Initialize [0,1] [0,1], Unitary (Permute [1,0]), Measure [0,1]]
        @?= sort ["QAlloc", "X", "QAlloc", "MeasureFree", "MeasureFree"]
  , testCase "a qubit that is used after its measurement is preserved" $
      operations [Measure [0], Unitary H, Measure [0]] @?= sort ["QAlloc", "Measure", "H", "MeasureFree"]
  , testCase "a qubit that is prepared after its measurement is not" $
      operations [Measure [0], Initialize [0] [1], Measure [0]]
        @?= sort ["QAlloc", "MeasureFree", "QAlloc", "X", "MeasureFree"]
  , testCase "the empty program" $ operations [] @?= []
  ]
  where operations prog = sort [ op | Node name _ _ <- readNodes (showHugr prog)
                                    , Just op <- [stripPrefix "tket.quantum." name] ]

malformed :: TestTree
malformed = testGroup "Programs that are not well-formed"
  [ rejects "an operator on some of the qubits" "1 of 2 qubits" [Unitary X, Measure [0,1]]
  , rejects "an ill-typed operator" "ArityMismatch" [Unitary (X ∘ C X)]
  , rejects "an axis that is not Hermitian" "UnprovenHermitian" [Unitary (R SX (1/3))]
  , rejects "too few values" "1 values for 2 qubits" [Initialize [0,1] [0]]
  ]
  where
    rejects name message prog = testCase name $
      (try (evaluate (length (showHugr prog))) :: IO (Either ErrorCall Int)) >>= \case
        Left e  -> assertBool (show e) (message `isInfixOf` show e)
        Right _ -> assertFailure "accepted"

--------------------------------------------------------------------------------
-- Quantinuum's simulator
--------------------------------------------------------------------------------

-- | Each outcome occurs about as often as the answer says: within five standard
--   deviations, and five shots for the rare ones. An outcome of probability
--   zero never occurs.
simulated :: FilePath -> String -> Int -> Application -> Property
simulated python name shots (Application _ prog expected) = counterexample (showProgram prog) $ ioProperty $ do
  directory <- getTemporaryDirectory
  (path, file) <- openTempFile directory "program.hugr"
  hPutStr file (showHugr prog) >> hClose file
  output <- readProcess python ["test/hurg.py", path, show shots, name] "" `finally` removeFile path
  let counts = latest expected $ M.fromList
        [ (map (\c -> if c == '1' then 1 else 0) bits, read count) | count : more <- map words (lines output), let bits = concat more ]
      close os p = let mean = p * fromIntegral shots
                   in abs (fromIntegral (M.findWithDefault 0 os counts) - mean) <= 5 * sqrt mean + 5
  pure $ counterexample (show expected ++ "\n" ++ show counts) $
    M.keysSet counts `S.isSubsetOf` M.keysSet (M.filter (> 1e-9) expected) .&&. sum counts == shots
      .&&. conjoin [ close os p | (os, p) <- M.toList expected ]

-- | The simulator gives the results of `evalProg`, for all measurements.
simulatedAsQPP :: FilePath -> Program -> Property
simulatedAsQPP python prog =
  simulated python "Quest" 2000 (Application "" prog (probabilities (prog_qubits prog) prog))

simulator :: FilePath -> TestTree
simulator python = localOption (QuickCheckTests 25) $ testGroup "Quantinuum's simulator" $
  [ testProperty "random programs" $ \(RandomProgram prog) -> simulatedAsQPP python prog
  , testProperty "many controls and other axes" $ \(Hard op) -> op_qubits op > 0 ==> simulatedAsQPP python (turned op) ]
  ++ [ testProperty name $ once (simulatedAsQPP python prog) | (name, prog) <- examples ]
  ++ [ testGroup "applications" [ testProperty (title a) $ once (simulated python "Quest" 2000 a) | a <- applications ]
     , testGroup "large" [ testProperty (title a) $ once (simulated python "Quest" 100 a) | a <- large ]
     , testGroup "large Clifford circuits" [ testProperty (title a) $ once (simulated python "Stim" 2000 a) | a <- largeClifford ] ]

main :: IO ()
main = lookupEnv "HUGR_PYTHON" >>= \python ->
  defaultMain $ localOption (QuickCheckMaxSize 5) $ testGroup "HUGR backend" $
  [ testGroup "toTket"
      [ testProperty "the same operator" $ \(RandomQOp _ op) -> sameOperator (QC.fromQOp op)
      , testProperty "the same operator, many controls and other axes" $ \(Hard op) -> sameOperator (QC.fromQOp op)
      , testProperty "the same operator, Fourier transform" $ \(QFTSize n) -> sameOperator (QC.fromQOp (qft n))
      , testProperty "the same operator, gates that are undone later" $ \(Undone circuit) -> sameOperator circuit
      , testProperty "the same operator, products of phases" $ \ps -> sameOperator (together ps) .&&. sameOperator (apart ps)
      , testProperty "one operator takes no more gates than its phases" $ \(Phases n ts) ->
          let ps = Phases n [ t | t@(All, _, _) <- ts ] in
          counterexample (show (nativeGates (together ps), nativeGates (apart ps))) (nativeGates (together ps) <= nativeGates (apart ps))
      , testProperty "only gates of Tket" $ \(RandomQOp _ op) (Hard op') -> onlyTket op .&&. onlyTket op'
      ]
  , fixedGates
  , testProperty "showHugr has the results of evalProg" $ \(RandomProgram prog) -> sameResults prog
  , fixedPrograms
  , testGroup "Applications" [ testProperty (title a) $ once (rightAnswer a) | a <- applications ]
  , malformed
  ] ++ map simulator (toList python)
