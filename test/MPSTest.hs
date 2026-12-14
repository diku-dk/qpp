{-# LANGUAGE ScopedTypeVariables #-}

-- | MPS-internal invariants that the cross-backend suites can't see:
--
--   * Canonical-center validity: every site left of `center_site` must be a
--     left isometry, every site right of it a right isometry. All probability
--     computations (`measure1`, `sampleAll`) silently assume this; a stale
--     center gives *wrong probabilities* while the state vector itself stays
--     correct (so `BackendValidation` passes).
--   * Truncation that actually binds: `approxCfg` with maxBond smaller than
--     the exact bond dimension. (`SamplingTest`'s truncation case uses a
--     maxBond above the state's exact bond dim, so the truncating branch of
--     `decompose` was never exercised.)
--   * Profiling stats under binding truncation.
--   * Deterministic program-level oracle vs the Matrix backend: same RNG in,
--     same outcomes and same collapsed state out.
--   * `R` about an axis that the `genPauli`-based properties never generate:
--     a Pauli word under `Adjoint` or with a `Phase`, and a Hermitian unitary
--     that is no Pauli word (`H`, a controlled gate, a `Permute`).
--   * Sums at the edges: states without sites, operators on no qubits.
--   * The arity check: `apply` rejects a state on another number of qubits.
module Main where

import QPP
import QPP.Semantics (Convertible(..))
-- The backend under test is imported open, as a program that uses it would
-- import it. The Matrix backend is the reference and has the same names, so
-- it is the qualified one.
import QPP.Semantics.MPS
import qualified QPP.Semantics.Matrix as MS
import QPP.Semantics.Matrix (CMat)

import Control.Exception (ErrorCall, evaluate, try)
import Data.List (isInfixOf)
import qualified Data.Vector as V
import qualified Numeric.LinearAlgebra as H

import Test.Tasty
import Test.Tasty.HUnit
import Test.Tasty.QuickCheck

import Generators hiding (tol)   -- `tol` is the field of `EvalCfg` here
import Programs.QFT (qft)
import Programs.QuantumAdder (addConstant)
import QPP.Util (toBits')

------------------------------------------------------------------------
-- Canonical-center validity
------------------------------------------------------------------------

isoTol :: Double
isoTol = 1e-8

-- | ‖A₀A₀† + A₁A₁† − I‖₁ — zero for a left isometry, a site before the
--   centre. Its rows belong to the bond after the site.
leftIsoDefect :: Site -> Double
leftIsoDefect (Site x0 x1) =
  let g = (x0 H.<> H.tr x0) + (x1 H.<> H.tr x1)
  in mDiff g (identCMat (H.rows x0))

-- | ‖A₀†A₀ + A₁†A₁ − I‖₁ — zero for a right isometry, a site after the
--   centre. Its columns belong to the bond before the site.
rightIsoDefect :: Site -> Double
rightIsoDefect (Site x0 x1) =
  let g = (H.tr x0 H.<> x0) + (H.tr x1 H.<> x1)
  in mDiff g (identCMat (H.cols x0))

-- | All isometry violations of the claimed canonical form, as (site, side,
--   defect) triples. Empty iff `center_site` is a valid orthogonality center.
centerDefects :: MPS -> [(Int, String, Double)]
centerDefects st =
  let c  = center_site st
      sV = sites st
      n  = V.length sV
      defL = [ (p, "left-iso",  d) | p <- [0 .. c-1],   let d = leftIsoDefect  (sV V.! p), d > isoTol ]
      defR = [ (p, "right-iso", d) | p <- [c+1 .. n-1], let d = rightIsoDefect (sV V.! p), d > isoTol ]
  in defL ++ defR

centerProp :: MPS -> Property
centerProp st =
  let defects = centerDefects st
  in counterexample
       ("center_site=" ++ show (center_site st) ++ " invalid; defects: " ++ show defects)
       (null defects)

assertCenterValid :: String -> MPS -> Assertion
assertCenterValid msg st =
  let defects = centerDefects st
  in assertBool (msg ++ ": center_site=" ++ show (center_site st)
                     ++ " invalid; defects: " ++ show defects)
                (null defects)

------------------------------------------------------------------------
-- Generators
------------------------------------------------------------------------

zerosKet :: Int -> StateT
zerosKet n = ket (replicate n 0)

-- | Two independent ops on the same register, applied in sequence. The first
--   op parks the center inside its own support; the second op's support may
--   be disjoint from it, which is exactly where stale-center bugs live.
data OpPair = OpPair Int QOp QOp
instance Show OpPair where
  show (OpPair n a b) =
    "OpPair{n=" ++ show n ++ "} " ++ showOp a ++ "  THEN  " ++ showOp b
instance Arbitrary OpPair where
  arbitrary = do
    n <- choose (2, 4)
    d <- choose (1, 3)
    OpPair n <$> genQOpAt n d <*> genQOpAt n d
  shrink (OpPair n a b) =
    [ OpPair n a' b | a' <- shrinkQOp n a ] ++
    [ OpPair n a b' | b' <- shrinkQOp n b ]

-- | A unitary/measure/unitary/measure-all program plus a fixed RNG prefix.
data RandProg = RandProg Int Program [Double]
instance Show RandProg where
  show (RandProg n prog rs) =
    "RandProg{n=" ++ show n ++ ", rng=" ++ show (take 4 rs) ++ "...}\n"
    ++ unlines (map show prog)
instance Arbitrary RandProg where
  arbitrary = do
    n   <- choose (2, 4)
    op1 <- genQOpAt n 3
    op2 <- genQOpAt n 3
    ks  <- sublistOf [0 .. n-1]
    -- Stay away from 0/1 so that FP noise in the computed probabilities
    -- cannot flip an outcome between backends.
    rs  <- vectorOf (4*n) (choose (0.02, 0.98))
    return (RandProg n [ Unitary op1, Measure ks, Unitary op2, Measure [0 .. n-1] ] rs)

------------------------------------------------------------------------
-- Center-validity properties
------------------------------------------------------------------------

prop_center_after_op :: RandomQOp -> Property
prop_center_after_op (RandomQOp n op) =
  centerProp (applyOp op (zerosKet n))

prop_center_after_op_pair :: OpPair -> Property
prop_center_after_op_pair (OpPair n a b) =
  centerProp (applyOp b (applyOp a (zerosKet n)))

-- | The state *vector* must be right even when the center bookkeeping is the
--   only thing under suspicion (mpsToDenseVec is center-agnostic).
prop_dense_after_op_pair :: OpPair -> Property
prop_dense_after_op_pair (OpPair n a b) =
  let dMPS = mpsToDenseVec (applyOp b (applyOp a (zerosKet n)))
      dMS  = MS.evalOp b H.<> MS.evalOp a H.<> MS.ket (replicate n 0)
  in dMPS ~~ dMS

prop_center_after_measure :: OpPair -> Property
prop_center_after_measure (OpPair n a b) =
  forAll (choose (0, n-1)) $ \k ->
  forAll (choose (0.02, 0.98)) $ \r ->
    let st          = applyOp b (applyOp a (zerosKet n))
        (st', _, _) = measure1 (st, [], [r]) k
    in centerProp st'

------------------------------------------------------------------------
-- Program-level oracle vs the Matrix backend (deterministic, same RNG)
------------------------------------------------------------------------

prop_program_oracle :: RandProg -> Property
prop_program_oracle (RandProg n prog rs) =
  let (stM, outsM, _) = MS.evalProg  prog (MS.ket (replicate n 0)) rs
      (stP, outsP, _) = evalProg prog (zerosKet n)             rs
  in counterexample ("outcomes: MS=" ++ show outsM ++ " MPS=" ++ show outsP)
       (outsM == outsP)
     .&&. (mpsToDenseVec stP ~~ stM)
     .&&. centerProp stP

------------------------------------------------------------------------
-- Binding truncation
------------------------------------------------------------------------

-- | 4-qubit circuit whose state needs bond dimension 4 at the middle cut.
--   Two layers of overlapping two-qubit rotations with incommensurate angles
--   give only 2 there: every one of them that touches qubit 3 has Z on it, so
--   qubit 3 stays in |0⟩, and the suite once took the 4 that a non-canonical
--   sum left in store for the state's need. The two rotations applied last
--   reach across the cut, from qubit 0 to 2 and from 1 to 3, with X on
--   qubit 3.
entangler :: QOp
entangler = foldr1 Compose
  [ 1 <@ R (Tensor Y (Tensor (Id 1) X)) (2/9)
  ,      R (Tensor X (Tensor (Id 1) X)) (1/3) @> 1
  ,      R (Tensor X X) (1/3) @> 2
  , 1 <@ R (Tensor Y Y) (1/4) @> 1
  , 2 <@ R (Tensor Z Z) (1/5)
  ,      R (Tensor Y X) (2/7) @> 2
  , 1 <@ R (Tensor X Z) (3/8) @> 1
  , 2 <@ R (Tensor Y Z) (1/7)
  ]

entangledKet :: EvalCfg -> StateT
entangledKet c = applyOp entangler ((zerosKet 4) { cfg = c })

truncTests :: TestTree
truncTests = testGroup "Binding truncation (approxCfg)"
  [ testCase "entangler needs bond 4 at the middle cut, and 4 is stored" $ do
      let st    = entangledKet defaultCfg
          dense = MS.evalOp entangler H.<> MS.ket [0,0,0,0]
      length (filter (> 1e-9) (H.toList (H.singularValues (H.reshape 4 (H.flatten dense))))) @?= 4
      V.toList (bondDimensions st) @?= [1,2,4,2]

  , testCase "Exact matches dense reference" $
      assertClose "entangler" (MS.evalOp entangler H.<> MS.ket [0,0,0,0])
                              (mpsToDenseVec (entangledKet defaultCfg))

  , testCase "loose Truncate (maxBond 64) matches dense reference" $
      assertClose "entangler/loose"
        (MS.evalOp entangler H.<> MS.ket [0,0,0,0])
        (mpsToDenseVec (entangledKet (approxCfg 64 1e-12)))

  , testCase "binding Truncate (maxBond 2): runs, bond ≤ 2, norm ≤ 1" $ do
      let st   = entangledKet (approxCfg 2 1e-12)
          nrm  = norm st
      assertBool ("max bond = " ++ show (maxBondDimension st))
                 (maxBondDimension st <= 2)
      assertBool ("norm = " ++ show nrm) (nrm <= 1 + 1e-9 && nrm > 0.1)
      assertCenterValid "post-truncation" st

  , testCase "binding Truncate (maxBond 2): profile populated, error bounded" $ do
      let cfg0    = approxCfg 2 1e-12
          (st, p) = applyProfiled (evalOp entangler)
                                  ((zerosKet 4) { cfg = cfg0 })
      assertBool ("nSVDs = "      ++ show (nSVDs p))      (nSVDs p > 0)
      assertBool ("maxBondDim = " ++ show (maxBondDim p)) (maxBondDim p <= 2)
      assertBool ("discardedWeight = " ++ show (discardedWeight p))
                 (discardedWeight p > 0)
      -- Cauchy–Schwarz: (Σ√δ)² ≥ Σδ
      assertBool "normError² ≥ discardedWeight"
                 (normError p * normError p >= discardedWeight p - 1e-15)
      -- normError is a 2-norm bound on the truncation error of this
      -- (unitary-only) run, so it bounds the fidelity loss vs the exact state.
      let dExact  = mpsToDenseVec (entangledKet defaultCfg)
          dTrunc  = mpsToDenseVec st
          overlap = H.norm_2 (H.flatten (H.tr dExact H.<> dTrunc))
      assertBool ("normError = " ++ show (normError p) ++ " not usefully small")
                 (normError p < 0.9)
      assertBool ("overlap = " ++ show overlap ++ " < 1 - normError = "
                  ++ show (1 - normError p))
                 (overlap >= 1 - normError p - 1e-9)

  , testCase "the discarded weight of c·ψ is |c|² times that of ψ" $ do
      -- A move of the center across the middle cut truncates bond dimension
      -- 4 to 2. The state is `scalar` times what its sites hold, so the
      -- weight that the cut discards from the state carries |scalar|².
      let st       = (entangledKet defaultCfg) { cfg = approxCfg 2 1e-12 }
          far      = if center_site st >= 2 then 0 else 3
          cut s    = snd (moveCenterToPhys far s)
          (p1, p3) = (cut st, cut (3 .* st))
      assertBool ("discardedWeight = " ++ show (discardedWeight p1))
                 (discardedWeight p1 > 1e-6)
      assertBool ("discardedWeight " ++ show (discardedWeight p3)
                  ++ " against 9 × " ++ show (discardedWeight p1))
                 (abs (discardedWeight p3 - 9 * discardedWeight p1) < 1e-9)
      assertBool ("normError " ++ show (normError p3)
                  ++ " against 3 × " ++ show (normError p1))
                 (abs (normError p3 - 3 * normError p1) < 1e-9)
  ]

------------------------------------------------------------------------
-- Sums are compressed in canonical form
------------------------------------------------------------------------

-- | The Schmidt ranks of a state at the bonds of its stored chain, from its
--   dense vector. Bond k separates the logical qubits that sites 0..k-1 hold
--   from the others.
schmidtRanks :: MPS -> [Int]
schmidtRanks st = [ rank k | k <- [1 .. n-1] ]
  where
    n       = V.length (sites st)
    amps    = H.toList (H.flatten (mpsToDenseVec st))
    held    = V.toList (phys2log st)
    bit i q = (i `div` 2^(n-1-q)) `mod` 2
    index i = foldl (\acc q -> 2*acc + bit i q) 0
    rank k  =
      let m  = H.assoc (2^k, 2^(n-k)) 0
                 [ ((index i (take k held), index i (drop k held)), a) | (i, a) <- zip [0 :: Int ..] amps ]
          sv = H.toList (H.singularValues (m :: CMat))
      in length (filter (> 1e-8 * maximum (1e-300 : sv)) sv)

storedBonds :: MPS -> [Int]
storedBonds = drop 1 . V.toList . bondDimensions

-- | A cap far above any bond dimension here, and a relative threshold of
--   about 1e-12 in place of the machine precision of `Exact`: rounding
--   leaves singular values of that size, which `Exact` may keep.
roundedCfg :: EvalCfg
roundedCfg = approxCfg 64 1e4

basis6 :: [Bit]
basis6 = [1,0,1,1,0,1]

ghzState, wState :: Int -> MPS
ghzState n = applyOp (foldr1 Compose ([k <@ C X @> (n-2-k) | k <- [n-2, n-3 .. 0]] ++ [H @> (n-1)])) (zerosKet n)
wState n = (1 / sqrt (fromIntegral n)) .* foldr1 (.+)
  [ ket [ if j == k then 1 else 0 | j <- [0 .. n-1] ] | k <- [0 .. n-1] ]

-- | `addWithin` stacks the sites of two states, and the stacked sites are not
--   isometries. `compress` once swept over them once, truncating as it
--   went: the stored bond dimensions were above the Schmidt ranks, and a
--   cap discarded weight that the state did not have to lose.
canonicalSumTests :: TestTree
canonicalSumTests = testGroup "A sum is compressed in canonical form"
  [ testCase "the Fourier transform of a basis state is stored as a product state" $
      V.toList (bondDimensions (applyOp (qft 6) (ket basis6))) @?= replicate 6 1
  , testCase "maxBond 1 discards nothing of it" $ do
      let (st, p) = applyProfiled (evalOp (qft 6)) ((ket basis6) { cfg = approxCfg 1 1 })
      assertBool ("discardedWeight = " ++ show (discardedWeight p)) (discardedWeight p < 1e-20)
      assertBool ("norm = " ++ show (norm st)) (abs (norm st - 1) < 1e-9)
      assertClose "qft 6" (MS.evalOp (qft 6) H.<> MS.ket basis6) (mpsToDenseVec st)
  , testCase "a sum of basis states is stored with its Schmidt ranks" $
      V.toList (bondDimensions (wState 6)) @?= [1,2,2,2,2,2]
  , testCase "a GHZ state keeps bond dimension 2 through the Fourier transform" $
      V.toList (bondDimensions (applyOp (qft 8) (ghzState 8))) @?= [1,2,2,2,2,2,2,2]
  , testCase "a W state through the Fourier transform is stored with its Schmidt ranks" $ do
      let st = applyOp (qft 8) ((wState 8) { cfg = roundedCfg })
      storedBonds st @?= schmidtRanks st
      assertBool ("stored " ++ show (storedBonds st)) (maximum (storedBonds st) > 2)
  , testCase "the adder keeps a sum of three basis states at bond dimension 3" $ do
      -- Every state of this run is a sum of three product states. The
      -- rounding of its 6076 decompositions leaves singular values of about
      -- 1e-14, above the machine precision, which the default configuration
      -- must not keep. The constant is large: its phase gates have angles up
      -- to 98765432 π, which are exact only when reduced modulo 2.
      let n        = 32
          a        = 98765432 :: Integer
          xs       = [12345678, 9101112, 13141516] :: [Integer]
          number x = ket (toBits' n x)
          sumOf ys = (1 / sqrt 3) .* foldr1 (.+) (map number ys)
          (st, p)  = applyProfiled (evalOp (addConstant n a)) (sumOf xs)
      assertBool ("maxBondDim = " ++ show (maxBondDim p)) (maxBondDim p <= 3)
      assertBool ("stored " ++ show (storedBonds st)) (maximum (storedBonds st) <= 3)
      let off = H.magnitude (inner (sumOf (map (+ a) xs)) st - 1)
      assertBool ("the three sums, off by " ++ show off) (off < 1e-12)
      assertBool "nothing is counted as discarded"
                 (discardedWeight p == 0 && normError p == 0)

  , testCase "the bond dimensions kept do not depend on the threshold" $ do
      -- The Fourier transform of three basis states has Schmidt values down
      -- to 1e-6, and its gates have exact phases, so nothing lies between
      -- the Schmidt values and the rounding of the run. Every threshold in
      -- that gap must keep the Schmidt rank 3. A threshold on the singular
      -- values of the first sweep of a compression, which are not Schmidt
      -- values, kept 4.
      --
      -- The rounding of the run leaves singular values of up to about 2e-14
      -- times the largest: a threshold of 1e-14 keeps 5 of them, and one of
      -- 2e-14 or more keeps the 3. The thresholds therefore start at 1e-13.
      let n      = 32
          xs     = [12345678, 9101112, 13141516] :: [Integer]
          three  = (1 / sqrt 3) .* foldr1 (.+) [ket (toBits' n x) | x <- xs]
          kept t = maxBondDim . snd $
                     applyProfiled (evalOp (qft n))
                                   (three { cfg = defaultCfg { tol = t } })
      map kept [1e-13, 1e-12, 1e-11, 1e-10] @?= [3, 3, 3, 3]
  ]

-- | After any operator on a basis state, every stored bond dimension is the
--   Schmidt rank of the state at that bond.
prop_stored_bonds_are_schmidt_ranks :: RandomQOp -> Property
prop_stored_bonds_are_schmidt_ranks (RandomQOp n op) =
  let st = applyOp op ((zerosKet n) { cfg = roundedCfg })
  in storedBonds st === schmidtRanks st

prop_stored_bonds_after_two_ops :: OpPair -> Property
prop_stored_bonds_after_two_ops (OpPair n a b) =
  let st = applyOp b (applyOp a ((zerosKet n) { cfg = roundedCfg }))
  in storedBonds st === schmidtRanks st

-- | Under a cap, the distance from the exact state is at most the profile's
--   `normError`: every cut is made in canonical form, so the square root of
--   its discarded weight is the distance it adds.
prop_trunc_error_bounded :: RandomQOp -> Property
prop_trunc_error_bounded (RandomQOp n op) =
  forAll (elements [1, 2]) $ \chi ->
    let (st, p) = applyProfiled (evalOp op) ((zerosKet n) { cfg = approxCfg chi 1 })
        exact   = mpsToDenseVec (applyOp op (zerosKet n))
        err     = H.norm_2 (H.flatten (exact - mpsToDenseVec st))
    in counterexample ("distance = " ++ show err ++ ", profile = " ++ show p)
         (err <= normError p + 1e-9)

-- | Random ops under a binding bond cap: must not crash, must respect the cap
--   both in the state and in the reported profile.
prop_trunc_bond_capped :: RandomQOp -> Property
prop_trunc_bond_capped (RandomQOp n op) =
  let (st, p) = applyProfiled (evalOp op)
                              ((zerosKet n) { cfg = approxCfg 2 1e-12 })
  in counterexample ("max bond = " ++ show (maxBondDimension st)
                     ++ ", profile = " ++ show p)
       (maxBondDimension st <= 2 && maxBondDim p <= 2)

------------------------------------------------------------------------
-- Profiling: statistics must follow the evaluation, not one branch of it
------------------------------------------------------------------------

-- | Componentwise comparison with FP slack on the accumulated doubles.
profApprox :: Profile -> Profile -> Property
profApprox p q =
  counterexample (show p ++ " /≈ " ++ show q) $
        nSVDs p == nSVDs q
    &&  maxBondDim p == maxBondDim q
    &&  abs (discardedWeight p - discardedWeight q) < 1e-12
    &&  abs (normError p - normError q) < 1e-12

-- | The profile is a pure annotation: the profiled entry point computes the
--   very same state as the plain one.
prop_profiled_matches_plain :: RandomQOp -> Property
prop_profiled_matches_plain (RandomQOp n op) =
  let st = zerosKet n
  in fst (applyProfiled (evalOp op) st) === applyOp op st

-- | Under Exact evaluation nothing is ever discarded.
prop_exact_run_zero_error :: RandomQOp -> Property
prop_exact_run_zero_error (RandomQOp n op) =
  let (_, p) = applyProfiled (evalOp op) (zerosKet n)
  in counterexample (show p)
       (discardedWeight p == 0 && normError p == 0)

-- | Profiles accumulate along the execution path: evaluating `b ∘ a` reports
--   exactly the two segments' profiles combined.
prop_path_additive :: OpPair -> Property
prop_path_additive (OpPair n a b) =
  let st0       = zerosKet n
      (st1, p1) = applyProfiled (evalOp a) st0
      (st2, p2) = applyProfiled (evalOp b) st1
      (stC, pC) = applyProfiled (evalOp (Compose b a)) st0
  in stC === st2 .&&. profApprox pC (p1 <> p2)

-- | Evaluating `C a` includes evaluating `a` (on the projected true-branch)
--   plus the projection/merge work, so its SVD count must dominate the count
--   for `a` placed on the same register. This is the property the old
--   cfg-embedded counters violated (they reported the *fewer* SVDs of
--   whichever branch's state survived the merge). A state carries the
--   profile of its run again. The two branches of a sum both carry the
--   profile of the state that they were computed from, and `sumOn` counts it
--   once; this case and `prop_path_additive` check that it counts every
--   decomposition, and none twice.
profileTests :: TestTree
profileTests = testGroup "Profiling"
  [ testCase "C a counts the controlled branch's SVD work" $ do
      let inner = Compose (R (Tensor Y Y) (1/3)) (R (Tensor X Z) (1/4))
          nSVDsOf op = nSVDs (snd (applyProfiled (evalOp op) (zerosKet 3)))
          nC = nSVDsOf (C inner)
          nA = nSVDsOf (Tensor (Id 1) inner)
      assertBool ("nSVDs: C=" ++ show nC ++ " standalone=" ++ show nA)
                 (nC >= nA && nA > 0)

  , testCase "identity qubits in a controlled operand cost no decompositions" $ do
      -- C (X ⊗ Id 30) has the support of C X, the qubits 0 and 1, and its sum
      -- is compressed at their two sites: once in each of the two sweeps.
      let n          = 32
          plus       = applyOp (foldr1 Tensor (replicate n H)) (zerosKet n)
          nSVDsOf op = nSVDs (snd (applyProfiled (evalOp op) plus))
      op_support (C (Tensor X (Id 30))) @?= op_support (C X)
      nSVDsOf (C (Tensor X (Id 30))) @?= nSVDsOf (Tensor (C X) (Id 30))
      nSVDsOf (C (Tensor X (Id 30))) @?= 2

  , testCase "a control under a pending Permute compresses its own sites only" $ do
      -- Qubit 3 of 7 is at site 3 before and after the reversal, so the
      -- center moves are the same and any further SVD is compression. The
      -- sum of a one-qubit control is at one site and needs none.
      let n          = 7
          plus       = applyOp (foldr1 Tensor (replicate n H)) (zerosKet n)
          reversed   = applyOp (Permute [n-1, n-2 .. 0]) plus
          gate       = Tensor (Id 3) (Tensor (C (Phase (1/3))) (Id 3))
          run st     = applyProfiled (evalOp gate) st
          nSVDsOn    = nSVDs . snd . run
      nSVDsOn reversed @?= nSVDsOn plus
      assertCenterValid "under a Permute" (fst (run reversed))
      assertClose "under a Permute"
        (MS.evalOp (Compose gate (Permute [n-1, n-2 .. 0])) H.<> mpsToDenseVec plus)
        (mpsToDenseVec (fst (run reversed)))
  ]

------------------------------------------------------------------------
-- Rotation axes: Phase/Adjoint inside the axis, and axes that are no Pauli word
------------------------------------------------------------------------

axisCases :: TestTree
axisCases = testGroup "Rotation axes"
  [ testGroup "R with Phase/Adjoint in the axis"
      [ testCase lbl $ assertClose lbl (MS.evalOp op) (to (evalOp op) :: CMat)
      | (lbl, op) <-
          [ ("R (Phase (1/3) ⊗ X) (1/2)",
              R (Tensor (Phase (1/3)) X) (1/2))
          , ("R (Adjoint (Phase (1/3) ⊗ X)) (1/2)",
              R (Adjoint (Tensor (Phase (1/3)) X)) (1/2))
          , ("R (Adjoint (Phase (1/2) ⊗ X ⊗ Z)) (2/3)",
              R (Adjoint (Tensor (Phase (1/2)) (Tensor X Z))) (2/3))
          , ("R (Adjoint (Adjoint (Phase (1/3) ⊗ Y))) (1/2)",
              R (Adjoint (Adjoint (Tensor (Phase (1/3)) Y))) (1/2))
          ]
      ]
    -- The rule for `R u θ` is cos(πθ/2) − i sin(πθ/2) u for every axis u, so
    -- the axis may be any Hermitian unitary.
  , testGroup "R about a Hermitian unitary that is no Pauli word"
      [ testCase lbl $ do
          assertClose lbl (MS.evalOp op) (to (evalOp op) :: CMat)
          let st = applyOp op (ghzState (op_qubits op))
          assertCenterValid lbl st
          assertClose (lbl ++ " on a GHZ state")
            (MS.evalOp op H.<> mpsToDenseVec (ghzState (op_qubits op)))
            (mpsToDenseVec st)
      | (lbl, op) <-
          [ ("R H (1/2)",                  R H (1/2))
          , ("R (H ⊗ I) (1/3)",            R (Tensor H (Id 1)) (1/3))
          , ("R (C X) (1/2)",              R (C X) (1/2))
          , ("R (H ⊗ C Z) (2/3)",          R (Tensor H (C Z)) (2/3))
          , ("R (Permute [1,0]) (1/3)",    R (Permute [1,0]) (1/3))
          , ("C (R (C X ⊗ H) (1/4))",      C (R (Tensor (C X) H) (1/4)))
          , ("R (R (Z ⊗ X) (1/2) ∘ (X ⊗ I) ∘ R (Z ⊗ X) (-1/2)) (1/3)",
              R (Compose (R (Tensor Z X) (1/2))
                  (Compose (Tensor X (Id 1)) (R (Tensor Z X) (-1/2)))) (1/3))
          ]
      ]
  ]

------------------------------------------------------------------------
-- Sums at the edges
------------------------------------------------------------------------

edgeCases :: TestTree
edgeCases = testGroup "Sums without sites"
  [ testCase "two states without sites add their scalars" $
      assertClose "2 + 1"
        ((1 H.>< 1) [3])
        (mpsToDenseVec (((2 :: ComplexT) .* ket []) .+ ket []))
  , testCase "a rotation on no qubits is a number" $
      let op = R (Phase 1) (1/3)
      in assertClose "R (Phase 1) (1/3)" (MS.evalOp op) (to (evalOp op) :: CMat)
  , testCase "a rotation about the identity changes no site" $ do
      let op      = Tensor (Id 1) (R (Id 2) (1/3))
          (st, p) = applyProfiled (evalOp op) (ghzState 3)
      nSVDs p @?= 0
      assertClose "R (Id 2) (1/3)"
        (MS.evalOp op H.<> mpsToDenseVec (ghzState 3)) (mpsToDenseVec st)
  ]

------------------------------------------------------------------------
-- Arity
------------------------------------------------------------------------

-- | An operator acts on a state of its own number of qubits. The function of
--   an evaluated operator would act on the first qubits of a longer state, so
--   `apply` compares the two numbers, as the other backends do.
arityTests :: TestTree
arityTests = testGroup "A state on another number of qubits is rejected"
  [ testCase "apply, a longer state" $
      rejected "2-qubit operator cannot act on a 3-qubit state"
        (apply (evalOp (C X)) (zerosKet 3))
  , testCase "apply, a shorter state" $
      rejected "2-qubit operator cannot act on a 1-qubit state"
        (apply (evalOp (C X)) (zerosKet 1))
  , testCase "applyOp" $
      rejected "2-qubit operator cannot act on a 3-qubit state"
        (applyOp (C X) (zerosKet 3))
  , testCase "applyProfiled" $
      rejected "2-qubit operator cannot act on a 3-qubit state"
        (fst (applyProfiled (evalOp (C X)) (zerosKet 3)))
  , testCase "a unitary step of a program" $
      let (st, _, _) = evalProg [Unitary (C X)] (zerosKet 3) []
      in rejected "2-qubit operator cannot act on a 3-qubit state" st
  ]
  where
    rejected msg result = do
      r <- try (evaluate result)
      case r of
        Left (err :: ErrorCall) -> assertBool (show err) (msg `isInfixOf` show err)
        Right _                 -> assertFailure "the operator was applied"

-- | A phase has the period 2 in its angle: e^{iπ(q+2k)} = e^{iπq}. The angle
--   is reduced as a `Rational`, so the period holds to rounding for every k.
--   Converted unreduced, the product of π with a large angle is rounded, and
--   the phase is off by about 1e-16 times the angle.
prop_phase_period :: Property
prop_phase_period =
  forAll (choose (-127, 127)) $ \num ->
  forAll (choose (0, 6)) $ \e ->
  forAll (choose (-10^(12 :: Int), 10^(12 :: Int))) $ \k ->
    let q     = fromInteger num / 2 ^ (e :: Int) :: Rational
        amp t = inner (ket [1]) (applyOp (C (Phase t)) (ket [1]))
    in counterexample (show (q, k)) $
         H.magnitude (amp (q + 2 * fromInteger k) - amp q) < 1e-14

------------------------------------------------------------------------

qcOpts :: TestTree -> TestTree
qcOpts = localOption (QuickCheckTests 100) . localOption (QuickCheckMaxSize 5)

main :: IO ()
main = defaultMain $ testGroup "MPSTest"
  [ qcOpts $ testGroup "Canonical-center validity"
      [ testProperty "valid after a random op"        prop_center_after_op
      , testProperty "valid after two ops"            prop_center_after_op_pair
      , testProperty "dense state right after two ops" prop_dense_after_op_pair
      , testProperty "valid after measure1"           prop_center_after_measure
      ]
  , qcOpts $ testGroup "Program oracle vs the Matrix backend"
      [ testProperty "same RNG ⇒ same outcomes + same state" prop_program_oracle ]
  , truncTests
  , qcOpts $ testGroup "Truncation properties"
      [ testProperty "bond ≤ maxBond under binding cap" prop_trunc_bond_capped
      , testProperty "distance from the exact state ≤ normError" prop_trunc_error_bounded ]
  , canonicalSumTests
  , qcOpts $ testGroup "Stored bond dimensions"
      [ testProperty "are the Schmidt ranks after a random op" prop_stored_bonds_are_schmidt_ranks
      , testProperty "are the Schmidt ranks after two ops"     prop_stored_bonds_after_two_ops ]
  , profileTests
  , qcOpts $ testGroup "Profiling properties"
      [ testProperty "profiled state ≡ plain state"     prop_profiled_matches_plain
      , testProperty "Exact run has zero error"         prop_exact_run_zero_error
      , testProperty "profiles add along Compose paths" prop_path_additive
      ]
  , axisCases
  , edgeCases
  , arityTests
  , qcOpts $ testGroup "Phase"
      [ testProperty "has the period 2 in its angle" prop_phase_period ]
  ]
