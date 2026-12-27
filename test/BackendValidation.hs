{-# LANGUAGE ScopedTypeVariables #-}
module Main where

import QPP
import QPP.Util (permInvert)
import QPP.Numbers.Floating (ComplexT)
import QPP.Semantics (Convertible(..), eval, evalProgWith, identity, measureWith)
import QPP.Semantics.Matrix.Generic (Matrix(..), basis)
import QPP.Semantics.Statevector (Action, act)
import qualified QPP.Semantics.Matrix            as MS
import qualified QPP.Semantics.Matrix.Exact      as MSX
import qualified QPP.Semantics.MPS               as MPS
import qualified QPP.Semantics.Statevector       as SV
import qualified QPP.Semantics.Statevector.Exact as SVX
import QPP.Semantics.Matrix (CMat)
import Programs.QFT (qft)

import Control.Exception (ErrorCall, evaluate, try)
import Data.Foldable (toList)
import Numeric.LinearAlgebra (rows)
import qualified Numeric.LinearAlgebra as H

import Test.Tasty
import Test.Tasty.HUnit
import Test.Tasty.QuickCheck

import Generators

------------------------------------------------------------------------
-- Properties
------------------------------------------------------------------------

-- | The MPS validator produces the same matrix as the Matrix backend's evalOp.
prop_mps_matches_ms :: RandomQOp -> Property
prop_mps_matches_ms (RandomQOp _ op) =
  let mref = MS.evalOp op
      mmps = to (MPS.evalOp op) :: CMat
  in mref ~~ mmps

-- | The Statevector validator produces the same matrix as the Matrix backend's evalOp.
prop_sv_matches_ms :: RandomQOp -> Property
prop_sv_matches_ms (RandomQOp _ op) =
  let mref = MS.evalOp op
      msv  = to (SV.evalOp op) :: CMat
  in mref ~~ msv

-- | The rounded matrices of the exact backends are those of the Matrix backend's evalOp.
prop_exact_matches_ms :: RandomQOp -> Property
prop_exact_matches_ms (RandomQOp _ op) =
  let mref = MS.evalOp op
  in mref ~~ to (MSX.evalOp op) .&&. mref ~~ to (SVX.evalOp op)

-- | Our matrices for any numbers, with the numbers of hmatrix's, give the same
--   operators and programs, as matrices and as functions.
prop_matrices_of_any_numbers :: RandomQOp -> Property
prop_matrices_of_any_numbers (RandomQOp n op) =
  forAll (vectorOf n (elements [0, 1])) $ \bits ->
  forAll (infiniteListOf (choose (0, 0.999999))) $ \rng ->
    let program          = [Unitary op, Measure [0 .. n-1], Unitary op]
        (ref, os, _)     = MS.evalProg program (MS.ket bits) rng
        (ψ, os', _)      = evalProgWith (times . eval) (measureWith times) program (basis bits) rng
        (φ, os'', _)     = evalProgWith (act . eval) (measureWith apply) program (basis bits) rng
    in conjoin [ MS.evalOp op ~~ dense (eval op), MS.evalOp op ~~ dense (act (eval op) (identity n))
               , ref ~~ dense ψ, ref ~~ dense φ, os === os', os === os'' ]
  where
    times = (∘) :: Matrix ComplexT -> Matrix ComplexT -> Matrix ComplexT
    apply = act :: Action (Matrix ComplexT) -> Matrix ComplexT -> Matrix ComplexT
    dense :: Matrix ComplexT -> CMat
    dense m = (height m H.>< width m) (toList (entries m))

-- | `applyOp` is a name of every backend, with @applyOp e = apply (evalOp e)@,
--   and on the same basis state all backends give the same state.
prop_applyOp :: RandomQOp -> Property
prop_applyOp (RandomQOp n op) =
  forAll (vectorOf n (elements [0, 1])) $ \bits ->
    let ref   = MS.apply (MS.evalOp op) (MS.ket bits)
        dense = MPS.mpsToDenseVec
    in conjoin $ map (ref ~~)
         [ MS.applyOp op (MS.ket bits)
         , SV.applyOp op (SV.ket bits)
         , SV.apply (SV.evalOp op) (SV.ket bits)
         , dense (MPS.applyOp op (MPS.ket bits))
         , dense (MPS.apply (MPS.evalOp op) (MPS.ket bits))
         , to (MSX.applyOp op (MSX.ket bits))
         , to (SVX.applyOp op (SVX.ket bits))
         , to (SVX.apply (SVX.evalOp op) (SVX.ket bits))
         ]

-- | MPS evalOp output is unitary: M · M† = I.
prop_unitary_mps :: RandomQOp -> Property
prop_unitary_mps (RandomQOp _ op) =
  let m = to (MPS.evalOp op) :: CMat
      n = rows m
  in (m H.<> H.tr m) ~~ identCMat n

-- | op ∘ adj op = I, evaluated under MPS.
prop_inverse_mps :: RandomQOp -> Property
prop_inverse_mps (RandomQOp n op) =
  let m = to (MPS.evalOp (Compose op (Adjoint op))) :: CMat
  in m ~~ identCMat (2 ^ n)

-- | adj (adj op) = op, evaluated under MPS.
prop_double_adjoint_mps :: RandomQOp -> Property
prop_double_adjoint_mps (RandomQOp _ op) =
  let m1 = to (MPS.evalOp op) :: CMat
      m2 = to (MPS.evalOp (Adjoint (Adjoint op))) :: CMat
  in m1 ~~ m2

-- | R ax 0 = Id (for any Pauli string ax).
prop_R_zero :: RotGen -> Property
prop_R_zero (RotGen n ax _) =
  let m = to (MPS.evalOp (R ax 0)) :: CMat
  in m ~~ identCMat (2 ^ n)

-- | R ax (2θ) = (R ax θ) ∘ (R ax θ).
prop_R_doubling :: RotGen -> Property
prop_R_doubling (RotGen _ ax θ) =
  let lhs = to (MPS.evalOp (R ax (2*θ))) :: CMat
      rhs = to (MPS.evalOp (Compose (R ax θ) (R ax θ))) :: CMat
  in lhs ~~ rhs

-- | R ax θ ∘ R ax (-θ) = Id.
prop_R_inverse :: RotGen -> Property
prop_R_inverse (RotGen n ax θ) =
  let m = to (MPS.evalOp (Compose (R ax θ) (R ax (-θ)))) :: CMat
  in m ~~ identCMat (2 ^ n)

-- | The angle of an `R` has the period 4 and that of a `Phase` the period 2,
--   in every backend and for any number of periods. The rounded backends share
--   the conversion `cisPi`, which reduces the angle as a `Rational`; an angle
--   multiplied by π unreduced is off by about 1e-16 times its size.
prop_angle_periods :: RotGen -> Property
prop_angle_periods (RotGen _ ax θ) =
  forAll (choose (-10 ^ (12 :: Int), 10 ^ (12 :: Int))) $ \k ->
    let turns       = fromInteger k :: Rational
        backends op = [ MS.evalOp op, to (MPS.evalOp op), to (SV.evalOp op), to (MSX.evalOp op), to (SVX.evalOp op) ] :: [CMat]
        same a b    = conjoin (zipWith (~~) (backends a) (backends b))
    in counterexample ("k = " ++ show k) $
         same (R ax (θ + 4 * turns)) (R ax θ)
         .&&. same (C (Phase (θ + 2 * turns))) (C (Phase θ))

-- | Permute π ∘ Permute (permInvert π) = Id.
prop_permute_inverse :: Perm -> Property
prop_permute_inverse (Perm p) =
  let n = length p
      m = to (MPS.evalOp (Compose (Permute p) (Permute (permInvert p)))) :: CMat
  in m ~~ identCMat (2 ^ n)

------------------------------------------------------------------------
-- Unit tests (fixed cases for regression coverage)
------------------------------------------------------------------------

-- | Compare op's matrix across all backends.
caseAllBackends :: String -> QOp -> TestTree
caseAllBackends lbl op = testCase lbl $ do
  let mref = MS.evalOp op
  assertClose ("MPS vs MS: " ++ lbl) mref (to (MPS.evalOp op))
  assertClose ("SV  vs MS: " ++ lbl) mref (to (SV.evalOp op))
  assertClose ("MSX vs MS: " ++ lbl) mref (to (MSX.evalOp op))
  assertClose ("SVX vs MS: " ++ lbl) mref (to (SVX.evalOp op))

primTests :: TestTree
primTests = testGroup "Primitives"
  [ caseAllBackends "I"  (Id 1)
  , caseAllBackends "X"  X
  , caseAllBackends "Y"  Y
  , caseAllBackends "Z"  Z
  , caseAllBackends "H"  H
  , caseAllBackends "SX" SX
  ]

phaseAngles :: [Rational]
phaseAngles = [0, 1/4, 1/2, 1, 2/3, -1/4, 5/4]

rotAngles :: [Rational]
rotAngles = [0, 1/8, 1/4, 1/3, 1/2, 2/3, 3/4, 1, 5/4, 2, -1/4, -1/2]

phaseTests :: TestTree
phaseTests = testGroup "Phase"
  [ caseAllBackends ("Phase " ++ show q) (Phase q) | q <- phaseAngles ]

idTests :: TestTree
idTests = testGroup "Identity"
  [ caseAllBackends ("Id " ++ show n) (Id n) | n <- [0, 1, 2, 3] ]

rotTests :: TestTree
rotTests = testGroup "Single-qubit rotations"
  [ caseAllBackends ("R " ++ axn ++ " " ++ show q) (R ax q)
  | (axn, ax) <- [("X", X), ("Y", Y), ("Z", Z)]
  , q <- rotAngles
  ]

multiRotTests :: TestTree
multiRotTests = testGroup "Multi-qubit rotations" $
  [ caseAllBackends ("R (X⊗Z) "   ++ show q) (R (Tensor X Z) q)
    | q <- [1/4, 1/3, 1/2, -1/4 :: Rational] ]
  ++
  [ caseAllBackends ("R (X⊗Y⊗Z) " ++ show q) (R (Tensor X (Tensor Y Z)) q)
    | q <- [1/4, 1/3, 1/2, -1/4 :: Rational] ]

permTests :: TestTree
permTests = testGroup "Permutations"
  [ caseAllBackends ("Permute " ++ show p) (Permute p)
  | p <- [[1,0], [2,0,1], [0,2,1], [3,1,2,0]]
  ]

tensorCases :: [(String, QOp)]
tensorCases =
  [ ("X ⊗ H",            Tensor X H)
  , ("X ⊗ Y ⊗ Z",        Tensor X (Tensor Y Z))
  , ("H ⊗ Permute[1,0]", Tensor H (Permute [1,0]))
  , ("(R Z 1/4) ⊗ H",    Tensor (R Z (1/4)) H)
  ]

composeCases :: [(String, QOp)]
composeCases =
  [ ("H ∘ X",             Compose H X)
  , ("X ∘ H ∘ X",         Compose X (Compose H X))
  , ("(R Z 1/3) ∘ H",     Compose (R Z (1/3)) H)
  , ("(H ⊗ I) ∘ (I ⊗ H)", Compose (Tensor H (Id 1)) (Tensor (Id 1) H))
  ]

controlledCases :: [(String, QOp)]
controlledCases =
  [ ("C X",              C X)
  , ("C H",              C H)
  , ("C (X ⊗ Y)",        C (Tensor X Y))
  , ("C (R Z 1/4)",      C (R Z (1/4)))
  , ("C (Permute [1,0])", C (Permute [1,0]))
  ]

dsumCases :: [(String, QOp)]
dsumCases =
  [ ("H ⊕ X",           DirectSum H X)
  , ("(R Z 1/3) ⊕ H",   DirectSum (R Z (1/3)) H)
  ]

adjCases :: [(String, QOp)]
adjCases =
  [ ("Adjoint H",                 Adjoint H)
  , ("Adjoint SX",                Adjoint SX)
  , ("Adjoint (R Z 1/3)",         Adjoint (R Z (1/3)))
  , ("Adjoint (R X 1/4)",         Adjoint (R X (1/4)))
  , ("Adjoint (R (X⊗Z) 1/4)",     Adjoint (R (Tensor X Z) (1/4)))
  , ("Adjoint (C X)",             Adjoint (C X))
  , ("Adjoint (Permute [2,0,1])", Adjoint (Permute [2,0,1]))
  ]

-- | A rotation about an axis without a Pauli factor is a scalar. The MPS
--   backend once evaluated it as a sum of two states and compressed the sites
--   from the center to the first qubit of the axis. An enclosing control then
--   took sites outside its own support from the other branch, in another
--   gauge. Each case is a counterexample that the property suite found, alone
--   or composed with its adjoint, whichever failed.
identityAxisCases :: [(String, QOp)]
identityAxisCases =
  [ ("C (C (Id 2) ∘ C (R (Id 2) 1))",
       C (Compose (C (Id 2)) (C turn)))
  , ("C (C (R (Id 2) 1) ∘ Permute [2,1,0])",
       C (Compose (C turn) (Permute [2,1,0])))
  , ("((R (Id 2) 1) ⊕ Id 2) ∘ Permute [1,0,2]",
       Compose (DirectSum turn (Id 2)) (Permute [1,0,2]))
  , ("u ∘ adj u, u = Permute [3,1,0,2] ∘ C (R (Id 2) 1 ⊗ I)",
       withAdjoint (Compose (Permute [3,1,0,2]) (C (Tensor turn (Id 1)))))
  , ("u ∘ adj u, u = C (C (Id 2) ∘ C (R (Id 2) 1))",
       withAdjoint (C (Compose (C (Id 2)) (C turn))))
  ]
  where turn          = R (Id 2) 1
        withAdjoint u = Compose u (Adjoint u)

qftCases :: [(String, QOp)]
qftCases = [("qft " ++ show n, qft n) | n <- [1, 2, 3, 4, 5]]

cases :: String -> [(String, QOp)] -> TestTree
cases groupName cs = testGroup groupName [ caseAllBackends lbl op | (lbl, op) <- cs ]

fixedTests :: TestTree
fixedTests = testGroup "Fixed cases"
  [ primTests
  , phaseTests
  , idTests
  , rotTests
  , multiRotTests
  , permTests
  , cases "Tensors"      tensorCases
  , cases "Compositions" composeCases
  , cases "Controlled"   controlledCases
  , cases "Direct sums"  dsumCases
  , cases "Adjoints"     adjCases
  , cases "Rotations about an identity axis" identityAxisCases
  , cases "QFT circuits" qftCases
  ]

-- | In every backend `applyOp` rejects a state on another number of qubits
--   than its operator.
arityTests :: TestTree
arityTests = testGroup "applyOp rejects a state of another size"
  [ testCase "Matrix"            $ rejected (MS.applyOp  (C X) (MS.ket  [0, 0, 0]))
  , testCase "Statevector"       $ rejected (SV.applyOp  (C X) (SV.ket  [0, 0, 0]))
  , testCase "MPS"               $ rejected (MPS.applyOp (C X) (MPS.ket [0, 0, 0]))
  , testCase "Matrix.Exact"      $ rejected (MSX.applyOp (C X) (MSX.ket [0, 0, 0]))
  , testCase "Statevector.Exact" $ rejected (SVX.applyOp (C X) (SVX.ket [0, 0, 0]))
  ]
  where
    rejected :: a -> Assertion
    rejected result = do
      r <- try (evaluate result)
      case r of
        Left (_ :: ErrorCall) -> return ()
        Right _               -> assertFailure "a 2-qubit operator was applied to 3 qubits"

------------------------------------------------------------------------
-- Property suite
------------------------------------------------------------------------

-- | Use a modest number of tests since each evaluates 5 backends + ≤ 16 columns.
qcOpts :: TestTree -> TestTree
qcOpts = localOption (QuickCheckTests 50) . localOption (QuickCheckMaxSize 5)

propTests :: TestTree
propTests = qcOpts $ testGroup "Properties"
  [ testProperty "MPS matches MS"           prop_mps_matches_ms
  , testProperty "SV  matches MS"           prop_sv_matches_ms
  , testProperty "MSX, SVX match MS"        prop_exact_matches_ms
  , testProperty "matrices of any numbers match MS" prop_matrices_of_any_numbers
  , testProperty "applyOp e = apply (evalOp e), the same in every backend" prop_applyOp
  , testProperty "MPS output is unitary"    prop_unitary_mps
  , testProperty "op ∘ adj op = I (MPS)"    prop_inverse_mps
  , testProperty "adj² (op) = op (MPS)"     prop_double_adjoint_mps
  , testProperty "R ax 0 = Id (MPS)"        prop_R_zero
  , testProperty "R ax 2θ = (R ax θ)²"      prop_R_doubling
  , testProperty "R ax θ ∘ R ax (-θ) = I"   prop_R_inverse
  , testProperty "angles have their periods in every backend" prop_angle_periods
  , testProperty "Permute π ∘ π⁻¹ = Id"    prop_permute_inverse
  ]

------------------------------------------------------------------------

main :: IO ()
main = defaultMain $ testGroup "BackendValidation" [fixedTests, arityTests, propTests]
