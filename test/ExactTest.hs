-- | The exact numbers ("QPP.Cyclo") and the exact semantics
--   ("QPP.Semantics.Exact").
--
--   The laws of arithmetic and the identities between circuits are checked
--   with `==`, without a tolerance. That the values are the right ones is
--   checked against the floating-point numbers and the state-vector backend.
--   `BackendValidation` also compares the matrices of this backend with those
--   of the others.
module Main where

import QPP
import QPP.Semantics (Convertible(..))
import QPP.Semantics.Exact
import QPP.Semantics.Matrix (CMat)
import qualified QPP.Complex as Rounded
import qualified QPP.Semantics.Statevector as SV
import Programs.QFT (qft)

import Control.Exception (ErrorCall(..), evaluate, try)
import Data.List (isInfixOf)
import Data.Ratio ((%))

import Test.Tasty
import Test.Tasty.HUnit
import Test.Tasty.QuickCheck

import Generators

main :: IO ()
main = defaultMain $ testGroup "ExactTest"
  [ numberTests, rootTests, partTests, limitTests, circuitTests, stateTests, programTests ]

--------------------------------------------------------------------------------
-- Numbers
--------------------------------------------------------------------------------

-- | A random sum Σ c·e^{iπq}, as its pairs (q, c). Every exact number is one.
newtype Sum = Sum [(Rational, Rational)] deriving Show

instance Arbitrary Sum where
  arbitrary = do
    size <- choose (0, 4)
    Sum <$> vectorOf size ((,) <$> genAngle <*> genRat)
  shrink (Sum terms) = Sum <$> shrinkList (const []) terms

genAngle :: Gen Rational
genAngle = do
  d <- elements [1, 2, 3, 4, 5, 6, 8, 9, 12, 15, 16]
  n <- choose (-2*d, 2*d)
  return (n % d)

exact :: Sum -> Cyclo
exact (Sum terms) = sum [ fromRational c * cisPi q | (q, c) <- terms ]

rounded :: Sum -> Rounded.ComplexT
rounded (Sum terms) = sum [ fromRational c * Rounded.cisPi q | (q, c) <- terms ]

-- | An exact number has this value, up to rounding.
(≈) :: Cyclo -> Rounded.ComplexT -> Property
(a :+ b) ≈ z = counterexample (show (a Rounded.:+ b) ++ " is not " ++ show z) $
  Rounded.magnitude ((a Rounded.:+ b) - z) < 1e-9 * (1 + Rounded.magnitude z)

infix 4 ≈

numberTests :: TestTree
numberTests = testGroup "Numbers"
  [ testProperty "+, -, * and adj have the values of the rounded ones" $ \s t ->
      let (x, y, a, b) = (exact s, exact t, rounded s, rounded t)
      in conjoin [ x + y ≈ a + b, x - y ≈ a - b, x * y ≈ a * b, adj x ≈ adj a ]
  , testProperty "+ and * are commutative, associative and distributive" $ \s t u ->
      let (x, y, z) = (exact s, exact t, exact u)
      in conjoin [ x + y === y + x, x * y === y * x, (x + y) + z === x + (y + z)
                 , (x * y) * z === x * (y * z), x * (y + z) === x*y + x*z, x - x === 0 ]
  , testProperty "adj respects + and *, and is its own inverse" $ \s t ->
      let (x, y) = (exact s, exact t)
      in conjoin [ adj (x + y) === adj x + adj y, adj (x * y) === adj x * adj y, adj (adj x) === x ]
  , testProperty "y / x * x == y" $ \s t ->
      let (x, y) = (exact s, exact t) in x /= 0 ==> y / x * x === y
  , testProperty "phases multiply by adding their angles, modulo 2" $
      forAll genAngle $ \p -> forAll genAngle $ \q -> forAll (choose (-10^(12::Int), 10^(12::Int))) $ \k ->
        cisPi p * cisPi q === cisPi (p + q + 2 * fromInteger k)
  , testProperty "the corners of a regular n-gon add to 0" $
      forAll genAngle $ \q -> forAll (choose (2, 40)) $ \n ->
        sum [ cisPi (q + 2 * d % n) | d <- [0 .. n-1] ] === 0
  , testProperty "numbers with different values are different" $ \s t ->
      Rounded.magnitude (rounded s - rounded t) > 1e-6 ==> exact s =/= exact t
  , testCase "a number that is rational is recognized" $
      asRational (cisPi (1/3) + cisPi (-1/3)) @?= Just 1
  , testCase "an irrational number is not" $ asRational (sqrt 2) @?= Nothing
  , testCase "show gives an expression" $
      show [ sqrt (1/2), -1/2, 0, cisPi (1/2) ] @?=
        "[1/2*cisPi(1/4) - 1/2*cisPi(3/4),-1/2,0,cisPi(1/2)]"
  , fails "1/0" "division by zero" (recip 0)
  ]

rootTests :: TestTree
rootTests = testGroup "Square roots"
  [ testProperty "sqrt r has the square r and the value of the rounded root" $
      forAll (choose (-20, 20)) $ \a -> forAll (choose (1, 20)) $ \b ->
        let r = a % b
        in sqrt (fromRational r) ^ (2 :: Int) === (fromRational r :: Cyclo)
           .&&. sqrt (fromRational r) ≈ sqrt (fromRational r Rounded.:+ 0)
  , testProperty "sqrt p has the value of the rounded root, for primes up to the limit" $
      forAll (elements [2, 3, 5, 7, 11, 13, 101, 103, 1009, 1019, 4001, 4003, 4093]) $ \p ->
        sqrt (fromInteger p) ≈ sqrt (fromInteger p Rounded.:+ 0)
  , testCase "abs and signum, when |x|² is rational" $ do
      abs (1 + cisPi (1/2)) @?= (sqrt 2 :: Cyclo)
      map signum [-2, 0, 3 * cisPi (1/5)] @?= [-1, 0, cisPi (1/5) :: Cyclo]
  , fails "sqrt (1 + sqrt 2)" "rational numbers only" (sqrt (1 + sqrt 2))
  , fails "exp 1"             "cisPi"             (exp 1)
  , fails "pi"                "cisPi"             pi
  ]

partTests :: TestTree
partTests = testGroup "Real and imaginary parts"
  [ testCase "terms that nearly cancel are rounded correctly" $ do
      -- (2 − √3)^8 = 18817 − 10864√3. The digits are those of Mathematica.
      let x = (2 - sqrt 3) ^ (8 :: Int) :: Cyclo
      realPart x       `isNear` 2.6571717083117823e-5
      magnitude x      `isNear` 2.6571717083117823e-5
      realPart (x * x) `isNear` 7.060561487452556e-10
  , testCase "a number that is not 0 has a value that is not 0" $ do
      let q = 1/2 - 1 / 2 ^ (100 :: Int)       -- 2·cos(πq) = 2·sin(π/2^100)
      realPart (cisPi q + cisPi (-q)) `isNear` (2 * pi / 2 ^ (100 :: Int))
  , testProperty "a :+ b has the parts a and b" $ \a b ->
      let z = a :+ b in (realPart z, imagPart z) === (a, b)
  , testProperty "adj x * x has imaginary part 0" $ \s ->
      imagPart (adj (exact s) * exact s) === 0
  , testProperty "magnitude has the rounded value" $ \s ->
      abs (magnitude (exact s) - Rounded.magnitude (rounded s)) < 1e-7
  ]

-- | Equal up to a relative error of a few units in the last place.
isNear :: RealT -> RealT -> Assertion
isNear a b = assertBool (show a ++ " is not " ++ show b) (abs (a - b) <= 1e-15 * abs b)

limitTests :: TestTree
limitTests = testGroup "The limit of 4096 phases"
  [ fails "1 / (1 + cisPi (1/8192))" "4096 phases" (recip (1 + cisPi (1/8192)))
  , fails "1 / (3 + cisPi 0.1)"      "4096 phases" (recip (3 + cisPi (toRational (0.1 :: Double))))
  , fails "sqrt 10007"               "4096 phases" (sqrt 10007)
  , fails "a phase with 5760 terms"  "4096 phases" (cisPi (-12673/15015))
  , localOption (mkTimeout 5000000) $
      let s = 1 + (cisPi (toRational (0.1 :: Double)) + cisPi (toRational (-0.1 :: Double))) / 2
      in fails "s / s, for s = 1 + cos 0.1π," "4096 phases" (s / s)
  , testCase "the denominator of an angle is not limited" $
      let w = cisPi (toRational (0.1 :: Double)) in w * adj w @?= 1
  ]

-- | Evaluating the number is an error with this text in its message.
fails :: String -> String -> Cyclo -> TestTree
fails name message x = testCase (name ++ " is an error") $ do
  result <- try (evaluate x)
  case result of
    Left (ErrorCall text) -> assertBool text (message `isInfixOf` text)
    Right value           -> assertFailure ("it has the value " ++ show value)

--------------------------------------------------------------------------------
-- Circuits and states
--------------------------------------------------------------------------------

circuitTests :: TestTree
circuitTests = small $ testGroup "Circuits are compared with =="
  [ testProperty "u ∘ adj u == Id" $ \(RandomQOp n u) ->
      evalOp (u ∘ adj u) == evalOp (Id n)
  , testCase "H ∘ X ∘ H == Z" $ assertBool "" (evalOp (H ∘ X ∘ H) == evalOp Z)
  , testCase "SX ∘ SX == X"   $ assertBool "" (evalOp (SX ∘ SX) == evalOp X)
  , testCase "R Z 1 /= Z, but R Z 1 == -i Z" $ do
      assertBool "" (evalOp (R Z 1) /= evalOp Z)
      assertBool "" (evalOp (R Z 1) == evalOp (Phase (-1/2) ⊗ Z))
  , testGroup "qft n is the Fourier matrix"
      [ testCase ("n = " ++ show n) $ map entries (basis n (applyOp (qft n))) @?= fourier (2^n)
      | n <- [1 .. 5] ]
  ]
  where
    basis n f     = [ f (ket (bitsOf n x)) | x <- [0 .. 2^n - 1] ]
    entries ψ     = [ inner (ket (bitsOf n y)) ψ | let n = n_qubits ψ, y <- [0 .. 2^n - 1] ]
    fourier size  = [ [ sqrt (1 / fromInteger size) * cisPi (2 * x * y % size) | y <- [0 .. size-1] ]
                    | x <- [0 .. size-1] ]

bitsOf :: Int -> Integer -> [Bit]
bitsOf n x = [ fromInteger (x `div` 2^k `mod` 2) | k <- reverse [0 .. n-1] ]

stateTests :: TestTree
stateTests = small $ testGroup "States"
  [ testProperty "a unitary keeps the length exactly" $ \(RandomQOp n u) ->
      forAll (genBits n) $ \bits -> let ψ = applyOp u (ket bits) in inner ψ ψ === 1
  , testProperty "a rounded state converts to the exact state with its amplitudes" $ \(RandomQOp n u) ->
      forAll (genBits n) $ \bits ->
        let ψ = SV.applyOp u (SV.ket bits) in to (from ψ :: StateT) === ψ
  , testCase "|0⟩ + |1⟩ normalized is H|0⟩" $
      normalize (ket [0] .+ ket [1]) @?= applyOp H (ket [0])
  , testProperty "a projected state is normalized exactly, whatever its length" $ \(RandomQOp n u) ->
      forAll (genBits n) $ \bits -> forAll (choose (0, n-1)) $ \k -> forAll (elements [0, 1]) $ \c ->
        let ψ = apply (measureProjection n k c) (applyOp u (ket bits))
            φ = normalize ψ
        in inner ψ ψ /= 0 ==> conjoin
             [ inner φ φ === 1, normalize φ === φ, normalize (3 .* ψ) === φ, normalize ((-1) .* ψ) =/= φ ]
  , testCase "a length that is not an exact number" $ do
      let ψ = apply (measureProjection 2 1 0) (applyOp ((I ⊗ H) ∘ C t ∘ (H ⊗ H)) (ket [0,0]))
          t = C (Phase (1/4))
          φ = normalize ψ
      inner ψ ψ @?= (6 + sqrt 2) / 8
      inner φ (apply (measureProjection 2 0 0) φ) @?= 4 / (6 + sqrt 2)
      inner φ (applyOp (Z ⊗ I) φ) @?= (2 - sqrt 2) / (6 + sqrt 2)
  , testCase "states of different lengths are added exactly when the roots are rational" $
      normalize (ket [0] .+ ket [1]) .+ normalize (ket [0] .- ket [1]) @?= sqrt 2 .* ket [0]
  , fails "the inner product of states of lengths 1 and √(2+√2)" "rational numbers only" $
      inner (ket [0]) (normalize (ket [0] .+ applyOp H (ket [0])))
  ]

genBits :: Int -> Gen [Bit]
genBits n = vectorOf n (elements [0, 1])

--------------------------------------------------------------------------------
-- Programs
--------------------------------------------------------------------------------

programTests :: TestTree
programTests = small $ testGroup "Programs"
  [ testProperty "the outcomes and the final state are those of the state-vector backend" $
      \(RandomQOp n u) ->
        forAll (genBits n) $ \bits ->
        forAll (listOf1 (choose (0, n-1))) $ \ks ->
        forAll (infiniteListOf (choose (0, 0.999999))) $ \rng ->
          let program = [ Unitary u, Measure ks, Unitary (adj u), Initialize [0] [1], Unitary u
                        , Measure [0 .. n-1] ]
              (ψ, outcomes, _)   = evalProg program (ket bits) rng
              (φ, outcomes', _) = SV.evalProg program (SV.ket bits) rng
          in outcomes === outcomes' .&&. (to ψ :: CMat) ~~ φ
  , testCase "outcomes whose probability is below the smallest Double" $ do
      let flips            = 1200
          program          = concat (replicate flips [Unitary H, Measure [0]])
          rng              = cycle [0.1, 0.7, 0.6, 0.2, 0.9]
          (ψ, outcomes, _) = evalProg program (ket [0]) rng
      reverse outcomes @?= [ if r < 0.5 then 0 else 1 | r <- take flips rng ]
      inner ψ ψ @?= 1
      assertBool "the rounded state" ((to ψ :: CMat) ≈≈ SV.ket (take 1 outcomes))
  , testCase "a probability after many unlikely outcomes" $ do
      -- Qubit 0 reads 1 with probability (2−√3)/4 in every round.
      let u        = H ∘ C (Phase (1/6)) ∘ H
          rounds   = concat (replicate 16 [Unitary (u ⊗ I), Measure [0], Unitary (X ⊗ I)])
          (ψ, _, _) = evalProg (Unitary (I ⊗ u) : rounds) (ket [0,0]) (repeat 0.99)
      inner ψ (apply (measureProjection 2 1 0) ψ) @?= (2 + sqrt 3) / 4
  , testCase "angles that come from a Double can be measured" $ do
      let angle q         = toRational (q :: Double)
          program         = [ Unitary (R Y (angle 0.1) ⊗ R Y (angle 0.7)), Measure [0]
                            , Unitary (C (R Y (1/8))), Measure [0, 1] ]
          rng             = [0.99, 0.3, 0.2]
          (_, outcomes, _)  = evalProg program (ket [0,0]) rng
          (_, outcomes', _) = SV.evalProg program (SV.ket [0,0]) rng
      outcomes @?= outcomes'
  ]
  where a ≈≈ b = norm (a .- b) < 1e-12

-- | Few and small random circuits: each is evaluated on every basis state.
small :: TestTree -> TestTree
small = localOption (QuickCheckTests 50) . localOption (QuickCheckMaxSize 5)
