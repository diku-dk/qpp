-- | The exact numbers ("QPP.Numbers.Exact" and the modules under it) and the
--   exact semantics ("QPP.Semantics.Statevector.Exact" and
--   "QPP.Semantics.Matrix.Exact").
--
--   The laws of arithmetic and the identities between circuits are checked
--   with `==`, without a tolerance. That the values are the right ones is
--   checked against the floating-point numbers and the state-vector backend.
--   `BackendValidation` also compares the matrices of these backends with those
--   of the others.
module Main where

import QPP
import QPP.Semantics (Convertible(..), gate, identity)
import QPP.Semantics.Statevector.Exact
import QPP.Semantics.Matrix (CMat)
import qualified QPP.Numbers.Floating as Rounded
import QPP.Numbers.Exact.Fraction (Fraction(..))
import QPP.Numbers.Exact.Radical (Radical(..))
import qualified QPP.Semantics.Matrix.Exact as MSX
import qualified QPP.Semantics.Matrix.Generic as Generic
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
  [ numberTests, rootTests, partTests, limitTests, circuitTests, stateTests, fractionTests
  , programTests ]

--------------------------------------------------------------------------------
-- Numbers
--------------------------------------------------------------------------------

-- | A random cyclotomic number Σ c·e^{iπq}, as its pairs (q, c). The amplitudes
--   of circuits are cyclotomic numbers.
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

exact :: Sum -> ComplexT
exact (Sum terms) = sum [ fromRational c * cisPi q | (q, c) <- terms ]

rounded :: Sum -> Rounded.ComplexT
rounded (Sum terms) = sum [ fromRational c * Rounded.cisPi q | (q, c) <- terms ]

-- | An exact number has this value, up to rounding.
(≈) :: ComplexT -> Rounded.ComplexT -> Property
(a :+ b) ≈ z = counterexample (show w ++ " is not " ++ show z) $
    Rounded.magnitude (w - z) < 1e-9 * (1 + Rounded.magnitude z)
  where w = toDouble a Rounded.:+ toDouble b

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
  , testProperty "roots of unity multiply by adding their angles, modulo 2" $
      forAll genAngle $ \p -> forAll genAngle $ \q -> forAll (choose (-10^(12::Int), 10^(12::Int))) $ \k ->
        cisPi p * cisPi q === cisPi (p + q + 2 * fromInteger k)
  , testProperty "the n-th roots of unity add to 0" $
      forAll genAngle $ \q -> forAll (choose (2, 40)) $ \n ->
        sum [ cisPi (q + 2 * d % n) | d <- [0 .. n-1] ] === 0
  , testProperty "numbers with different values are different" $ \s t ->
      Rounded.magnitude (rounded s - rounded t) > 1e-6 ==> exact s =/= exact t
  , testCase "real numbers are shown as expressions" $
      show [ sqrt 2, sqrt (1/12), -1/2, 0, cosPi (1/8) - 1, sqrt (2 - sqrt 2) / 3 :: RealT ] @?=
        "[sqrt(2),1/6*sqrt(3),-1/2,0,-1 + cosPi(1/8),1/3*sqrt(2 - sqrt(2))]"
  , testCase "complex numbers are shown by their parts" $
      show [ sqrt (1/2), cisPi (1/2), cisPi (-1/4) :: ComplexT ] @?=
        "[1/2*sqrt(2),0 :+ 1,1/2*sqrt(2) :+ (-1/2*sqrt(2))]"
  , fails "1/0" "Division by zero" (1 / 0 :: ComplexT)
  ]

-- | A positive number built with +, *, / and sqrt, and its rounded value. No
--   step cancels digits, so the rounded value is accurate.
newtype Root = Root (RealT, Double) deriving Show

instance Arbitrary Root where
  arbitrary = Root <$> (choose (0, 4) >>= gen)
    where
      gen :: Int -> Gen (RealT, Double)
      gen 0 = oneof
        [ do r <- (%) <$> choose (1, 12) <*> choose (1, 12)
             return (fromRational r, fromRational r)
        , do q <- elements [1/3, 1/4, 1/5, 1/8, 3/8]
             return (cosPi q, Rounded.cosPi q) ]
      gen n = oneof
        [ do { (x, a) <- gen (n-1); return (sqrt x, sqrt a) }
        , do { k <- choose (0, n-1); (x, a) <- gen k; (y, b) <- gen (n-1-k)
             ; elements [ (x + y, a + b), (x * y, a * b), (x / y, a / b) ] } ]

rootTests :: TestTree
rootTests = localOption (QuickCheckTests 60) $ testGroup "Square roots"
  [ testProperty "numbers with roots have the value of the rounded ones" $ \(Root (x, a)) ->
      counterexample (show (toDouble x)) $ abs (toDouble x - a) <= 1e-12 * a
  , testProperty "sqrt x ^ 2 == x and sqrt (x ^ 2) == x" $ \(Root (x, _)) ->
      sqrt x ^ (2::Int) === x .&&. sqrt (x ^ (2::Int)) === x
  , testProperty "sqrt x * sqrt y == sqrt (x * y)" $ \(Root (x, _)) (Root (y, _)) ->
      sqrt x * sqrt y === sqrt (x * y)
  , testProperty "(sqrt x - sqrt y) * (sqrt x + sqrt y) == x - y" $ \(Root (x, _)) (Root (y, _)) ->
      (sqrt x - sqrt y) * (sqrt x + sqrt y) === x - y
  , testProperty "x / (x - y) * (x - y) == x" $ \(Root (x, _)) (Root (y, _)) ->
      x /= y ==> x / (x - y) * (x - y) === x
  , testProperty "numbers are ordered as their rounded values" $ \(Root (x, a)) (Root (y, b)) ->
      abs (a - b) > 1e-9 * (a + b) ==> compare x y === compare a b
  , testCase "one number written in two ways" $ do
      sqrt (3 + 2 * sqrt 2)       @?= (1 + sqrt 2 :: RealT)
      sqrt (5 + 2 * sqrt 6)       @?= (sqrt 2 + sqrt 3 :: RealT)
      sqrt (2 + sqrt 2) / 2       @?= cosPi (1/8)
      1 / (1 + sqrt 6 - sqrt 2 * sqrt 3) @?= (1 :: RealT)      -- 1/(a + b√d) where a² = b²d
  , testCase "sqrt 2 lies between two fractions that agree in 45 digits" $ do
      let (a, b) = iterate (\(m, n) -> (m + 2*n, m + n)) (1, 1) !! 60 :: (Integer, Integer)
      assertBool "" (fromRational (a % b) < (sqrt 2 :: RealT) && sqrt 2 < (fromRational ((a + 2*b) % (a + b)) :: RealT))
  , testCase "the root of a large prime" $ sqrt 1000003 ^ (2 :: Int) @?= (1000003 :: RealT)
  , localOption (QuickCheckTests 25) $
    testProperty "the root of a complex number has a real part >= 0 and the square z" $ \s ->
      let w = sqrt (exact s) in w * w === exact s .&&. realPart w >= 0
  , testCase "the roots of -4 and i" $ do
      sqrt (-4)          @?= (0 :+ 2)
      sqrt (cisPi (1/2)) @?= cisPi (1/4)
  , testCase "abs and signum" $ do
      abs (1 + cisPi (1/2)) @?= (sqrt 2 :: ComplexT)
      map signum [-2, 0, 3 * cisPi (1/5)] @?= [-1, 0, cisPi (1/5) :: ComplexT]
      map signum [1 - sqrt 2, 0, sqrt 3 - sqrt 2] @?= [-1, 0, 1 :: RealT]
      abs (1 - sqrt 2) @?= (sqrt 2 - 1 :: RealT)
  , fails "the real number sqrt (-1)" "no real square root" (sqrt (-1) :: RealT)
  , fails "exp 1" "cisPi" (exp 1 :: ComplexT)
  , fails "pi"    "cisPi" (pi :: RealT)
  ]

partTests :: TestTree
partTests = testGroup "Real and imaginary parts, and rounding"
  [ testCase "terms that nearly cancel are rounded correctly" $ do
      -- (2 − √3)^8 = 18817 − 10864√3. The digits are those of Mathematica.
      let x = (2 - sqrt 3) ^ (8 :: Int)
      toDouble x                     `isNear` 2.6571717083117823e-5
      toDouble (magnitude (x :+ 0))  `isNear` 2.6571717083117823e-5
      toDouble (x * x)               `isNear` 7.060561487452556e-10
  , testCase "a number that is not 0 has a value that is not 0" $ do
      let q = 1/2 - 1 / 2 ^ (100 :: Int)       -- 2·cos(πq) = 2·sin(π/2^100)
      toDouble (2 * cosPi q) `isNear` (2 * pi / 2 ^ (100 :: Int))
  , testProperty "a :+ b has the parts a and b" $ \s t ->
      let (a, b) = (realPart (exact s), imagPart (exact t))
          z      = a :+ b
      in (realPart z, imagPart z) === (a, b)
  , testProperty "z == realPart z :+ imagPart z" $ \s ->
      let z = exact s in realPart z :+ imagPart z === z
  , testProperty "magnitude z ^ 2 == adj z * z" $ \s ->
      let z = exact s in (magnitude z ^ (2 :: Int) :+ 0) === adj z * z
  , testProperty "a Double keeps its value" $ \a -> toDouble (realToFrac a) === a
  ]

-- | Equal up to a relative error of a few units in the last place.
isNear :: Double -> Double -> Assertion
isNear a b = assertBool (show a ++ " is not " ++ show b) (abs (a - b) <= 1e-15 * abs b)

-- | An error has to come soon, too: each case has five seconds.
limitTests :: TestTree
limitTests = localOption (mkTimeout 5000000) $ testGroup "The limit of 4096 terms"
  [ fails "a root of unity with 5760 terms" "4096 terms" (cisPi (-12673/15015))
  , fails "the sum of the roots of 13 primes, to the power 13" "4096 terms" $
      sum (map sqrt [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43]) ^ (13 :: Int) / (1 :: RealT)
  , testCase "the denominator of an angle is not limited" $ do
      tenth * adj tenth @?= 1
      let w = cisPi (1 - 1 / (2^(61 :: Int) - 1))         -- a prime denominator
      w * adj w @?= 1
  , testCase "s / s == 1 for every s" $ let s = 3 + tenth in s / s @?= 1
  , testCase "a quotient is not written out, so it can have any angles" $ do
      let (z, w) = (1 + cisPi (1/8192), 3 + tenth)
      (z * recip z, w * recip w) @?= (1, 1)
      (1 / z + 1 / w) * (z * w) @?= z + w
      recip (recip w) @?= w
  -- The entries of a state have one denominator, and here it is a product of 8.
  , fails "a state whose amplitudes are 8 unrelated quotients" "4096 terms" $
      foldr1 (.+) [ (1 / (2 + cisPi (1 / 8^j))) .* ket (bitsOf 3 (j - 1)) | j <- [1 .. 8] ]
  ]
  where tenth = cisPi (toRational (0.1 :: Double))

-- | Evaluating the number is an error with this text in its message.
fails :: Show a => String -> String -> a -> TestTree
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
  , testProperty "matrices and functions are the same operators" $ \(RandomQOp n u) ->
      MSX.evalOp u === runOp (evalOp u) (identity n)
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
             [ inner φ φ === 1, norm φ === 1, normalize φ === φ, normalize (3 .* ψ) === φ
             , normalize ((-1) .* ψ) =/= φ, (norm ψ :+ 0) .* φ === ψ, inner φ ψ === (norm ψ :+ 0) ]
  , testCase "a length with a root in a root" $ do
      let ψ = apply (measureProjection 2 1 0) (applyOp ((I ⊗ H) ∘ C t ∘ (H ⊗ H)) (ket [0,0]))
          t = C (Phase (1/4))
          φ = normalize ψ
      norm ψ @?= sqrt ((6 + sqrt 2) / 8)
      (1 / (norm ψ :+ 0)) .* ψ @?= φ
      inner φ (apply (measureProjection 2 0 0) φ) @?= 4 / (6 + sqrt 2)
      inner φ (applyOp (Z ⊗ I) φ) @?= (2 - sqrt 2) / (6 + sqrt 2)
  , testCase "a state is shown as its numerators, and their denominator once" $ do
      show (normalize (ket [0] .+ 2 .* ket [1])) @?= "1\n2\ndivided by sqrt(5)"
      show (normalize (ket [0] .+ applyOp H (ket [0]))) @?= "1 + 1/2*sqrt(2)\n1/2*sqrt(2)    \ndivided by sqrt(2 + sqrt(2))"
      show (applyOp H (ket [0])) @?= "1/2*sqrt(2)\n1/2*sqrt(2)"
  , testCase "states of different lengths" $ do
      let bisector = normalize (ket [0] .+ applyOp H (ket [0]))
      inner (ket [0]) bisector @?= (cosPi (1/8) :+ 0)
      bisector @?= applyOp (R Y (1/4)) (ket [0])
      normalize (ket [0] .+ ket [1]) .+ normalize (ket [0] .- ket [1]) @?= sqrt 2 .* ket [0]
      norm (bisector .+ ket [0]) @?= 2 * cosPi (1/16)
  ]

genBits :: Int -> Gen [Bit]
genBits n = vectorOf n (elements [0, 1])

--------------------------------------------------------------------------------
-- One denominator
--------------------------------------------------------------------------------

-- | A state or an operator is a matrix u of numbers without division, over one
--   denominator d. These tests look at u and d themselves. The backends are
--   fast because a circuit computes with cyclotomic numbers in u and leaves d
--   as it is written, and that is what is checked here.
fractionTests :: TestTree
fractionTests = small $ testGroup "One denominator for a matrix"
  [ testProperty "a circuit has the denominator 1, as an operator and on a state" $ \(RandomQOp n u) ->
      forAll (genBits n) $ \bits ->
        denominator (MSX.evalOp u) == 1 && denominator (applyOp u (ket bits)) == 1
  , testProperty "a circuit leaves the denominator of a state as it is written" $ \(RandomQOp n u) ->
      forAll (genBits n) $ \bits -> forAll (choose (0, n-1)) $ \k -> forAll (elements [0, 1]) $ \c ->
        let ψ = normalize (apply (measureProjection n k c) (applyOp u (ket bits)))
        in denominator (applyOp (adj u) ψ) == denominator ψ
             && denominator (MSX.applyOp (adj u) ψ) == denominator ψ
  , testProperty "a program with measurements keeps the numerators cyclotomic" $ \(RandomQOp n u) ->
      forAll (genBits n) $ \bits -> forAll (infiniteListOf (choose (0, 0.999999))) $ \rng ->
        let program   = [ Unitary u, Measure [0], Unitary u, Measure [n-1], Unitary (adj u) ]
            (ψ, _, _) = evalProg program (ket bits) rng
        in cyclotomic ψ
  , testCase "32 controlled Hadamards" $ do
      let plus = applyOp (H ⊗ I) (ket [0,0])
          ψ    = applyOp (foldr1 (∘) (replicate 32 (C H))) plus
      assertBool "the denominator is 1" (denominator ψ == 1)
      ψ @?= plus
  , testCase "a denominator times 1 is written as it was" $ do
      let d = denominator (normalize (ket [0] .+ sqrt (1/3) .* ket [0] .+ sqrt (2/3) .* ket [1]))
      assertBool "it has a root in a root" (not (isBase d))
      assertBool "" (1 * d == d && d * 1 == d)
  , testCase "states with one denominator are added without multiplying it" $ do
      let ψ = normalize (ket [0] .+ 2 .* ket [1])
      assertBool "" (denominator (ψ .+ applyOp X ψ) == denominator ψ)
      ψ .+ applyOp X ψ @?= sqrt (18/5) .* applyOp H (ket [0])
  , testCase "a gate of four numbers with different denominators" $ do
      let zs = [ 1 / (2 + cisPi (1/7)), 1 / sqrt (2 + sqrt 2), 3, cisPi (1/3) / (1 + sqrt 5) ]
          g  = gate zs :: MSX.OpT
      [ inner (ket [r]) (MSX.apply g (ket [c])) | r <- [0, 1], c <- [0, 1] ] @?= zs
  , testCase "the direct sum of operators with different denominators" $ do
      let a = (1 / sqrt (2 + sqrt 2)) .* MSX.evalOp H
          b = (1 / (2 + cisPi (1/7))) .* MSX.evalOp (R Y (1/3))
          entry u x y = inner (ket x) (MSX.apply u (ket y))
      [ entry (a ⊕ b) [0, x] [0, y] | x <- [0, 1], y <- [0, 1] ] @?= [ entry a [x] [y] | x <- [0, 1], y <- [0, 1] ]
      [ entry (a ⊕ b) [1, x] [1, y] | x <- [0, 1], y <- [0, 1] ] @?= [ entry b [x] [y] | x <- [0, 1], y <- [0, 1] ]
  ]
  where
    denominator (_ :/ d) = d
    cyclotomic (u :/ _)  = all isBase (Generic.entries u)
    isBase (Base _)      = True
    isBase _             = False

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
  , testProperty "matrices and functions give the same exact states" $ \(RandomQOp n u) ->
      forAll (genBits n) $ \bits ->
      forAll (infiniteListOf (choose (0, 0.999999))) $ \rng ->
        let program            = [ Unitary u, Measure [0], Unitary u ]
            (ψ, outcomes, _)   = evalProg program (ket bits) rng
            (φ, outcomes', _)  = MSX.evalProg program (MSX.ket bits) rng
        in (ψ, outcomes) === (φ, outcomes')
  , testCase "angles that come from Doubles, with four measurements" $ do
      let (φ, outcomes', _) = SV.evalProg coins (SV.ket [0,0]) samples
          (ψ, outcomes, _)  = evalProg coins (ket [0,0]) samples
      outcomes @?= outcomes'
      norm ψ @?= 1
      assertBool "the rounded state" ((to ψ :: CMat) ≈≈ φ)
  , testCase "the sum of two states that were measured" $ do
      let measured rng = let (ψ, _, _) = evalProg coins (ket [0,0]) rng in ψ
          (ψ, φ)       = (measured samples, measured (map (1 -) samples))
      assertBool "ψ + φ" ((to (ψ .+ φ) :: CMat) ≈≈ (to ψ .+ to φ))
      ψ .+ φ .- φ @?= ψ
  , testCase "an amplitude of such a state" $ do
      -- Every second round returns qubit 1 to |0⟩, and all four outcomes are 1.
      let (ψ, _, _) = evalProg coins (ket [0,0]) samples
      inner (ket [1,0] .+ ket [0,0]) ψ @?= 1
  ]
  where
    a ≈≈ b  = norm (a .- b) < 1e-12
    coins   = concat (replicate 4 [Unitary (C X ∘ (R Y (angle 0.1234567) ⊗ R Y (angle 0.7654321))), Measure [0]])
    angle x = toRational (x :: Double)
    samples = [0.99, 0.3, 0.2, 0.71]

-- | Few and small random circuits: each is evaluated on every basis state.
small :: TestTree -> TestTree
small = localOption (QuickCheckTests 50) . localOption (QuickCheckMaxSize 5)
