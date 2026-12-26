-- | Programs for Quantinuum's machines and simulators.
--
--   `showHugr` writes a `Program` in the text format of HUGR, the program
--   representation that Quantinuum's tools read, with the operations of their
--   compiler Tket:
--
--   >  writeFile "bell.hugr" $ showHugr
--   >    [ Unitary (C X ∘ (H ⊗ I)), Measure [0,1] ]
--
--   The program is translated in two parts. `toTket` rewrites the circuit of
--   each operator to gates that Tket has. Its result is again a `QCirc`, equal
--   to the old one, so it can be evaluated, printed and drawn like any other.
--   `showHugr` then writes the gates, preparations and measurements in order.
--
--   The written program does what `evalProg` does from the state |0…0⟩:
--
--   [Results] Its result @c[i]@ is @outcomes !! i@, so the register c, read
--             from left to right, is the list of outcomes of `evalProg`.
--   [Phases]  A global phase cannot be observed and is left out. A phase under
--             a control is relative, and is kept.
--   [Wires]   `Permute` is not a gate: the wires exchange their qubits.
--   [Qubits]  A qubit is allocated when its wire is first used, and freed when
--             its state no longer matters. The file says how many qubits are
--             enough: one for each wire that is used, ancillas included.
--
--   A program that is not well-formed is an error. This includes a rotation
--   axis that `typeCheck` cannot prove Hermitian.
module QPP.Hurg (showHugr, toTket, tketGate) where

import Control.Monad (when, zipWithM_)
import Control.Monad.RWS.Strict (RWS, evalRWS, gets, modify, state, tell)
import Data.Foldable (for_, toList)
import Data.List (nub, sort)
import qualified Data.Map.Strict as M
import Data.Maybe (isJust, mapMaybe)
import qualified Data.Set as S
import QPP.QCirc.FromQOp (fromQOp)
import QPP.QCirc.Rewrite (diagonal, diagonalPhases, fuse, simplify)
import QPP.QCirc.Syntax
import QPP.Syntax
import QPP.TypeCheck (typeCheck)
import QPP.Util (reduceAngle)

--------------------------------------------------------------------------------
-- Tket's gates
--------------------------------------------------------------------------------

-- | The name of a gate in Tket, and its angle if it takes one. They are equal
--   up to a global phase. Tket measures angles in units of π, as `R` does.
tketGate :: QOp -> Maybe (String, Maybe Rational)
tketGate op = case op of
  X         -> gate "X"
  Y         -> gate "Y"
  Z         -> gate "Z"
  H         -> gate "H"
  SX        -> gate "V"
  R Z t | Just name <- lookup (reduceAngle 2 t) named -> gate name
  R X t     -> rotation "Rx" t
  R Y t     -> rotation "Ry" t
  R Z t     -> rotation "Rz" t
  C X       -> gate "CX"
  C Y       -> gate "CY"
  C Z       -> gate "CZ"
  C (R Z t) -> rotation "CRz" t
  C (C X)   -> gate "Toffoli"
  _         -> Nothing
  where
    gate name       = Just (name, Nothing)
    rotation name t = Just (name, Just t)
    named = [(1/4, "T"), (1/2, "S"), (1, "Z"), (-1/2, "Sdg"), (-1/4, "Tdg")]

-- | Rewrite a circuit to the gates of `tketGate`, `Permute` and global phases.
--   The wires that this adds after the old ones are ancillas: they hold |0⟩
--   before and after each gate of the old circuit. From such states the new
--   circuit does what the old one does, and the global phase is the same.
toTket :: QCirc -> QCirc
toTket (QCirc n gs) = QCirc (maximum (n : map (+ 1) (concatMap gateWires gs'))) gs'
  where gs' = lowerAll n gs

-- | Simplify a circuit on the wires below @anc@, and `lower` its gates.
lowerAll :: Wire -> [Gate] -> [Gate]
lowerAll anc = concatMap (lower anc) . simplified . dropControls . simplified
  where simplified = circ_gates . simplify . QCirc anc

-- | The rule C (v† ∘ g ∘ v) = v† ∘ C g ∘ v, in a list of gates: a gate and a
--   later one that undoes it do not need a control that everything between them
--   has.
dropControls :: [Gate] -> [Gate]
dropControls []             = []
dropControls (gate : later) = case mapMaybe (\c -> dropControl c gate later) (controls gate) of
  (gate', later') : _ -> dropControls (gate' : later')
  []                  -> gate : dropControls later

-- | Drop the control c from a gate and from the first later one that undoes it.
--   When c is 0, the two then act, and have to cancel. So a gate between them
--   blocks this if it can change c, or if it acts when c is 0 and may not commute
--   with them. Gates commute if they share no wire or are both diagonal.
dropControl :: Wire -> Gate -> [Gate] -> Maybe (Gate, [Gate])
dropControl c gate@(Gate v vs) later = case break (\g -> undoes g || blocks g) later of
  (between, undo : after) | undoes undo -> Just (uncontrol gate, between ++ uncontrol undo : after)
  _                                     -> Nothing
  where
    undoes g = c `elem` controls g && sort (gateWires g) == sort vs && null (circ_gates (fuse (QCirc 0 [gate, g])))
    blocks g@(Gate op ws) = c `notElem` controls g && (changes || collides)
      where changes  = c `elem` ws && not (diagonal op)
            collides = any (`elem` vs) (filter (/= c) ws) && not (diagonal op && diagonal v)
    uncontrol (Gate g ws) = let (k, op) = peelControls g in Gate (controlled (k-1) op) (filter (/= c) ws)

-- | The wires that control a gate. A phase is controlled by all of its wires.
controls :: Gate -> [Wire]
controls (Gate g ws) = take (fst (peelControls g)) ws

-- | A gate of a simplified circuit as gates of Tket. The wires from @anc@ on
--   hold |0⟩ before and after it.
lower :: Wire -> Gate -> [Gate]
lower anc gate@(Gate g ws) = case op of
  _ | isJust (tketGate g) -> [gate]
  Id _                    -> []
  Phase _   | k == 0      -> [gate]
  Permute _ | k == 0      -> [gate]

  -- diag(1, e^{iπt}) = e^{iπt/2} R Z t, with the last control as its target.
  Phase t | k <= 2 ->
    lower anc (Gate (controlled (k-1) (Phase (t/2))) (init cs)) ++ [Gate (controlled (k-1) (R Z t)) cs]

  -- Y, Z and H are X in another basis.
  _ | k >= 2, op /= X, Just v <- toZ op ->
    lower anc (Gate (controlled k X) ws) `within` [ Gate a ts | a <- v ++ [H] ]

  -- Two controls become one: an ancilla that holds their conjunction.
  _ | c : d : more <- cs ->
    lower (anc + 1) (Gate (controlled (k-1) op) (anc : more ++ ts)) `within` [Gate (C (C X)) [c, d, anc]]

  -- From here on there is at most one control.
  _ | Just v <- toZ op    -> [Gate (C Z) ws] `within` [ Gate a ts | a <- v ]
  SX                      -> concatMap (lower anc)        -- SX = e^{iπ/4} R X (1/2)
                               [Gate (C (Phase (1/4))) cs, Gate (C (R X (1/2))) ws]
  Permute p               -> concat [ [Gate (C (C X)) (cs ++ [a, b])] `within` [Gate (C X) [b, a]]
                                    | (a, b) <- swaps (zip ts (map (ts !!) p)) ]
  R a t                   -> let (v, qs) = diagonalize anc a ts in rotateZ cs t qs `within` v
  _ | Just ps <- diagonalPhases g -> cheaper (diagonalGates ws ps) (diagonalGates ws (unwrapped ps))
    | otherwise -> error ("QPP.Hurg.toTket: not a gate of a simplified circuit: " ++ show gate)
  where
    (k, op)  = peelControls g
    (cs, ts) = splitAt k ws

-- | An operator under k controls.
controlled :: Int -> QOp -> QOp
controlled k op = iterate C op !! k

-- | @g \`within\` v@ is v† ∘ g ∘ v: it runs v, then g, then the inverse of v.
within :: [Gate] -> [Gate] -> [Gate]
within [] _ = []
within g v  = v ++ g ++ reverse [ Gate (dagger a) ws | Gate a ws <- v ]

-- | Gates v, first to last, with a = v† ∘ Z ∘ v.
toZ :: QOp -> Maybe [QOp]
toZ a = case a of
  Z -> Just []
  X -> Just [H]
  Y -> Just [R X (1/2)]
  H -> Just [R Y (-1/4)]
  _ -> Nothing

-- | Gates v and wires qs with a = v† ∘ (Z on each of qs) ∘ v, for a Hermitian
--   operator a on the wires ts. A tensor product of I, X, Y, Z and H has them
--   factor by factor. For any other a, v writes the eigenvalue of a, which is
--   1 or -1, to the ancilla @anc@ as 0 or 1.
diagonalize :: Wire -> QOp -> [Wire] -> ([Gate], [Wire])
diagonalize anc a ts = case factors a ts of
  Just vs -> (concatMap fst vs, map snd vs)
  Nothing -> (lowerAll (anc + 1) [Gate (C a) (anc : ts)] `within` [Gate H [anc]], [anc])
  where
    factors (Id _) _ = Just []
    factors (Tensor u v) ws = (++) <$> factors u us <*> factors v vs
      where (us, vs) = splitAt (op_qubits u) ws
    factors op ws = (\v -> [ ([ Gate b [w] | b <- v ], w) | w <- ws ]) <$> toZ op

-- | The rotation by t about Z on each of the wires qs, under the controls cs, of
--   which there is at most one.
rotateZ :: [Wire] -> Rational -> [Wire] -> [Gate]
rotateZ cs t qs = case qs of
  []               -> lower 0 (Gate (controlled (length cs) (Phase (-t/2))) cs)
  [q]              -> [Gate (controlled (length cs) (R Z t)) (cs ++ [q])]
  [p, q] | null cs -> [Gate (C (R Z (-2*t))) [p, q], Gate (R Z t) [q]]
  p : more@(q : _) -> rotateZ cs t more `within` [Gate (C X) [p, q]]

-- | The swaps, first to last, that bring to each wire the qubit of its partner.
swaps :: [(Wire, Wire)] -> [(Wire, Wire)]
swaps [] = []
swaps ((to, from) : more) =
  [ (to, from) | to /= from ] ++ swaps [ (t, if f == to then from else f) | (t, f) <- more ]

-- | The operator diag(e^{iπp}), with an exponent p in ps for each value of the
--   wires ws. The last wire is rotated about Z by the difference of the two
--   exponents that it chooses between, which leaves their mean to the others.
diagonalGates :: [Wire] -> [Rational] -> [Gate]
diagonalGates [] ps = [ Gate (Phase p) [] | p <- ps ]
diagonalGates ws ps = diagonalGates cs means ++ multiplexed cs differences (last ws)
  where
    cs                   = init ws
    (means, differences) = unzip (pairs ps)
    pairs (p : q : more) = ((p + q) / 2, q - p) : pairs more
    pairs _              = []

-- | Exponents that differ from the given ones by multiples of 2, so that the
--   phases e^{iπp} are the same. An exponent is a sum of coefficients, one for
--   each set of wires that are all 1. Here the coefficients are reduced to
--   (-1, 1], and not the exponents, so that a product of a few phases has only a
--   few terms, and `diagonalGates` makes few gates.
unwrapped :: [Rational] -> [Rational]
unwrapped = wireByWire (+) . map (reduceAngle 2) . wireByWire subtract
  where
    wireByWire _ [p] = [p]
    wireByWire f ps  = l ++ zipWith f l r
      where (ps0, ps1) = splitAt (length ps `div` 2) ps
            l          = wireByWire f ps0
            r          = wireByWire f ps1

-- | The gate list with fewer two-qubit gates, for lists without Toffoli gates.
cheaper :: [Gate] -> [Gate] -> [Gate]
cheaper a b = if cost b < cost a then b else a
  where cost gs = length [ () | Gate _ [_, _] <- gs ]

-- | The rotation of the wire w about Z by one of the angles ts, which the
--   wires cs select.
multiplexed :: [Wire] -> [Rational] -> Wire -> [Gate]
multiplexed cs ts w = case cs of
  [] -> [ Gate (R Z t) [w] | t <- ts, t /= 0 ]
  c : more
    | [t] <- nub (zipWith (-) r l)     -- c adds the same angle in every case
      -> multiplexed more l w ++ [ Gate (C (R Z t)) [c, w] | t /= 0 ]
    | otherwise
      -> multiplexed more (zipWith (\t u -> (t + u) / 2) l r) w
      ++ multiplexed more (zipWith (\t u -> (t - u) / 2) l r) w `within` [Gate (C X) [c, w]]
  where (l, r) = splitAt (length ts `div` 2) ts     -- the angles for c = 0 and c = 1

--------------------------------------------------------------------------------
-- Programs
--------------------------------------------------------------------------------

-- | One gate, one qubit to prepare in a classical state, or one to measure.
data Action = Apply Gate | Prepare Wire Bit | Read Wire

actionWires :: Action -> [Wire]
actionWires action = case action of
  Apply gate  -> gateWires gate
  Prepare w _ -> [w]
  Read w      -> [w]

-- | The actions of a program, first to last.
programActions :: Program -> [Action]
programActions prog = concatMap step prog
  where
    n = prog_qubits prog
    step s = case s of
      Unitary op -> case typeCheck op of
        Right m | m == n    -> map Apply (circ_gates (toTket (fromQOp op)))
                | otherwise -> bad ("an operator on " ++ show m ++ " of " ++ show n ++ " qubits")
        Left e              -> bad (show e)
      Initialize ks vs
        | length ks == length vs -> zipWith Prepare ks vs
        | otherwise -> bad (show (length vs) ++ " values for " ++ show (length ks) ++ " qubits")
      Measure ks -> map Read (reverse ks)     -- in the order of `evalProg`
    bad message = error ("QPP.Hurg.showHugr: " ++ message)

-- | What follows an action: the wires whose states still matter, and the
--   number of measurements.
data Later = Later { needed :: S.Set Wire, measurements :: Int }

-- | For each action, what follows it.
laterThan :: [Action] -> [Later]
laterThan = drop 1 . scanr before (Later S.empty 0)
  where
    before action (Later ws m) = case action of
      Apply gate  -> Later (foldr S.insert ws (gateWires gate)) m
      Prepare w _ -> Later (S.delete w ws) m
      Read w      -> Later (S.insert w ws) (m + 1)

--------------------------------------------------------------------------------
-- Writing HUGR
--------------------------------------------------------------------------------

-- | A program in HUGR's text format. It starts at the function "main".
showHugr :: Program -> String
showHugr prog = "HUGRiHJv)@[]" ++ unlines     -- text, not compressed, no extensions defined
  ( [ "(hugr 0)", "", "(mod)", ""
    , "(define-func private _main (core.fn [] [])"
    , "  (meta (core.title \"main\"))"
    , "  (meta core.entrypoint)"
    , "  (meta (compat.meta_json \"tket.hint.expected_qubits\" " ++ show (show width) ++ "))"
    , "  (dfg [] [] (signature (core.fn [] []))"
    , "    (meta (core.order_hint.output_key " ++ show end ++ "))" ]
    ++ [ "    (meta (core.order_hint.order " ++ show a ++ " " ++ show b ++ "))" | (a, b) <- orders ]
    ++ [ "    " ++ showNode (key n `S.member` ordered) n | n <- nodes ]
    ++ ["  ))"] )
  where
    actions = programActions prog
    width   = S.size (S.fromList (concatMap actionWires actions))
    ordered = S.fromList (concat [ [a, b] | (a, b) <- orders ])
    ((), (nodes, orders)) =
      evalRWS (zipWithM_ perform actions (laterThan actions)) () (Held M.empty (end + 1))

-- | An operation with its inputs and outputs. The key is its name in orders.
data Node = Node { key :: Int, operation :: String, inputs, outputs :: [Link] }

-- | A value that one operation passes to another: its name and its type.
data Link = Link { linkName :: String, linkType :: String }

-- | The key of the end of the function.
end :: Int
end = 0

showNode :: Bool -> Node -> String
showNode withKey n =
  "((" ++ operation n ++ ") " ++ row linkName (inputs n) ++ " " ++ row linkName (outputs n)
    ++ " (signature (core.fn " ++ row linkType (inputs n) ++ " " ++ row linkType (outputs n) ++ "))"
    ++ (if withKey then " (meta (core.order_hint.key " ++ show (key n) ++ "))" else "") ++ ")"
  where row f ls = "[" ++ unwords (map f ls) ++ "]"

-- | What a wire holds: a qubit, or nothing since the node with the given key
--   freed its last one. A wire without a qubit is in the state |0⟩.
data Slot = Qubit Link | Freed Int

-- | The wires that have been used, and the first number that is not a name yet.
data Held = Held { slots :: M.Map Wire Slot, unused :: Int }

-- | Writes nodes and orders. The order (a, b) runs node a before node b. Apart
--   from orders, HUGR only runs a node after those that it gets its inputs from.
type Build = RWS () ([Node], [(Int, Int)]) Held

perform :: Action -> Later -> Build ()
perform action later = do
  case action of
    Apply (Gate (Phase _) _)     -> pure ()
    Apply (Gate (Permute ks) ws) -> permute (zip ws (map (ws !!) ks))
    Apply (Gate g ws)            -> for_ (tketGate g) $ \(name, angle) -> do
      a <- traverse constant angle
      quantum name ws (toList a) []
    -- The last qubit of w was freed after its last use, so w is in the state |0⟩.
    Prepare w v -> when (v == 1) (quantum "X" [w] [] [])
    Read w -> do
      b <- fresh boolType
      if w `S.member` needed later then quantum "Measure" [w] [] [b] else measureFree w b
      report (measurements later) b
  for_ (S.fromList (actionWires action) `S.difference` needed later) free

-- | Apply an operation of Tket to the qubits of some wires. Its inputs and
--   outputs are those qubits, followed by the given links.
quantum :: String -> [Wire] -> [Link] -> [Link] -> Build ()
quantum name ws ins outs = do
  old <- traverse qubit ws
  new <- traverse (const (fresh qubitType)) ws
  _   <- node ("tket.quantum." ++ name) (old ++ ins) (new ++ outs)
  zipWithM_ fill ws (map Qubit new)

-- | The qubit of a wire. It is allocated if the wire has none, but not before
--   the last one is freed: the program never holds more qubits than it has wires.
qubit :: Wire -> Build Link
qubit w = gets (M.lookup w . slots) >>= \case
  Just (Qubit q) -> pure q
  empty          -> do
    q <- fresh qubitType
    k <- node "tket.quantum.QAlloc" [] [q]
    sequence_ [ order freed k | Just (Freed freed) <- [empty] ]
    fill w (Qubit q)
    pure q

-- | Free the qubit of a wire, if it has one.
free :: Wire -> Build ()
free w = gets (M.lookup w . slots) >>= \case
  Just (Qubit q) -> node "tket.quantum.QFree" [q] [] >>= fill w . Freed
  _              -> pure ()

-- | Measure the qubit of a wire to the given bit, and free it.
measureFree :: Wire -> Link -> Build ()
measureFree w b = do
  q <- qubit w
  m <- fresh "tket.measurement.Measurement"
  node "tket.quantum.MeasureFree" [q] [m] >>= fill w . Freed
  _ <- node "tket.measurement.Read" [m] [b]
  pure ()

fill :: Wire -> Slot -> Build ()
fill w slot = modify $ \held -> held { slots = M.insert w slot (slots held) }

-- | Give to each wire what its partner holds.
permute :: [(Wire, Wire)] -> Build ()
permute pairs = modify $ \held ->
  let old = slots held
      new = M.fromList [ (to, slot) | (to, from) <- pairs, Just slot <- [M.lookup from old] ]
  in held { slots = new `M.union` (old `M.withoutKeys` S.fromList (map fst pairs)) }

-- | Report a bit as the result @c[i]@. HUGR's tools drop a result that has no
--   order to the end of the function.
report :: Int -> Link -> Build ()
report i b = do
  k <- node ("tket.result.result_bool \"c[" ++ show i ++ "]\"") [b] []
  order k end

-- | An angle in units of π.
constant :: Rational -> Build Link
constant t = do
  a <- fresh rotationType
  _ <- node ("core.load_const _ (compat.const_json " ++ rotationType ++ " " ++ show value ++ ")") [] [a]
  pure a
  where
    value = "{\"c\":\"ConstRotation\",\"v\":{\"half_turns\":" ++ show (fromRational t :: Double) ++ "}}"

-- | Write a node, and return its key.
node :: String -> [Link] -> [Link] -> Build Int
node op ins outs = do
  k <- number
  tell ([Node k op ins outs], [])
  pure k

order :: Int -> Int -> Build ()
order a b = tell ([], [(a, b)])

-- | A new link of the given type.
fresh :: String -> Build Link
fresh ty = (\i -> Link ('%' : show i) ty) <$> number

number :: Build Int
number = state $ \held -> (unused held, held { unused = unused held + 1 })

qubitType, boolType, rotationType :: String
qubitType    = "prelude.qubit"
boolType     = "(core.adt [[] []])"
rotationType = "tket.rotation.rotation"
