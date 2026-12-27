-- | Cyclotomic numbers: the numbers Σ c·e^{iπq} with rational c and q.
--
--   They are the linear combinations of roots of unity e^{iπq} over the rational
--   numbers ℚ, and form a field, the union of the cyclotomic fields ℚ(ζₙ) with
--   ζₙ = e^{2πi/n}. The amplitudes of circuits whose angles are rational multiples
--   of π are cyclotomic numbers. Here they are added, multiplied, conjugated
--   and compared without rounding. "QPP.Numbers.Exact" has their quotients and
--   their square roots.
--
--   A number is stored as a map from each q to its coefficient c. Roots of unity
--   multiply by adding their angles, so numbers multiply as polynomials do. The
--   one difficulty is that the roots of unity are linearly dependent:
--
--   >  e^{iπ(q+1)} = −e^{iπq}
--   >  Σ_{d=0}^{p-1} e^{iπ(q + 2d/p)} = 0    for every odd prime p
--
--   `sumOf` uses these relations to bring a number to its normal form. The first
--   brings q into [0,1). The second replaces the last of its p roots of unity,
--   the one with the largest `partOf`, by minus the sum of the others.
--
--   The roots of unity that remain are a basis. To see this, take the angles q
--   whose denominators divide n. There are n of them in [0,1), and for each odd
--   prime p that divides n we keep the fraction 1 − 1/p of them. That leaves
--   φ(2n). By the two relations they span ℚ(ζ₂ₙ), whose degree over ℚ is φ(2n),
--   so they are a basis of this field. Whether a root of unity is kept does not
--   depend on n. The normal form is therefore unique, and it has only roots of
--   unity from the smallest cyclotomic field that contains the number.
--
--   We use the second relation for the primes up to 8192 only, so we need not
--   find the large factors of a denominator. A number has at most 4096 terms. The
--   difference of two numbers then has at most 8192, too few for the relation of
--   a larger prime to make it 0.
module QPP.Numbers.Exact.Cyclo
  ( Cyclo, rootOfUnity, rational, inverse, asRational, coefficients, cosines, rounded, size, within
  ) where

import Data.List (foldl')
import qualified Data.Map.Strict as Map
import Data.Map.Strict (Map)
import Data.Ratio ((%), numerator, denominator)
import QPP.Algebra (HasAdjoint(..))

-- | The order is the one of the maps, and says nothing about the values. It is
--   there to put numbers in some fixed order.
newtype Cyclo = Cyclo (Map Rational Rational) deriving (Eq, Ord)


--------------------------------------------------------------------------------
-- Roots of unity and the normal form
--------------------------------------------------------------------------------

-- | The root of unity e^{iπq}.
rootOfUnity :: Rational -> Cyclo
rootOfUnity q = sumOf [(q, 1)]

-- | The normal form of the number Σ c·e^{iπq} with the pairs (q, c).
sumOf :: [(Rational, Rational)] -> Cyclo
sumOf terms = collect [ inUnitInterval r c | (q, c) <- terms, r <- inBasis q ]
  where
    inBasis q          = foldr (concatMap . reduceBy) [q] (filter odd (primes (denominator q)))
    inUnitInterval r c = let n = floor r :: Integer in (r - fromInteger n, if even n then c else -c)

-- | The second relation for the prime p. If e^{iπq} is the last of its p roots of
--   unity, these are the angles of minus the others. A minus sign adds 1.
reduceBy :: Integer -> Rational -> [Rational]
reduceBy p q
  | partOf p q < 1 - 1 % p = [q]
  | otherwise              = [ q + 1 + 2 * d % p | d <- [1 .. p-1] ]

-- | The same as `sumOf`, for angles that the two relations leave as they are. The
--   size is checked while the terms are added up, before some of them cancel.
collect :: [(Rational, Rational)] -> Cyclo
collect = Cyclo . Map.filter (/= 0) . foldl' add Map.empty
  where add terms (q, c) = within (Map.size terms + 1) (Map.insertWith (+) q c terms)

-- | The number of terms in the normal form.
size :: Cyclo -> Int
size (Cyclo a) = Map.size a

-- | The one limit on exact numbers. It is checked while a sum is added up,
--   before a division starts, and when a number gets a new square root.
within :: Integral n => n -> a -> a
within terms x
  | toInteger terms <= limit = x
  | otherwise = error ("An exact number has more than " ++ show limit ++ " terms. \
                       \Use angles with smaller denominators, or fewer square roots.")

limit :: Integer
limit = 4096


--------------------------------------------------------------------------------
-- Arithmetic
--------------------------------------------------------------------------------

instance Num Cyclo where
  Cyclo a + Cyclo b = collect (Map.toList a ++ Map.toList b)
  Cyclo a * Cyclo b = sumOf [ (p + q, c * d) | (p, c) <- Map.toList a, (q, d) <- Map.toList b ]
  negate (Cyclo a)  = Cyclo (Map.map negate a)
  fromInteger n     = rational (fromInteger n)
  abs               = error "Cyclo: an absolute value need not be a cyclotomic number"
  signum            = error "Cyclo: z/|z| need not be a cyclotomic number"

-- | The rational number c.
rational :: Rational -> Cyclo
rational c = sumOf [(0, c)]

-- | 1/x, if it is short enough to write out. It is found by rationalizing the
--   denominator, as in 1/(a + b√2) = (a − b√2) / (a² − 2b²). Let x be in ℚ(ζₙ),
--   let p be a prime that divides n, and m = n/p. The other Galois conjugates of
--   x over the subfield ℚ(ζₘ) have the product y, and x·y is the norm of x in
--   this subfield.
--
--   1/x can have up to n/2 terms, and for an angle that was a `Double`, n is
--   about 2^55. We write 1/x out in the fields ℚ(ζₙ) with n <= 128, and for a
--   single term in every field. It is used to print a quotient: arithmetic
--   keeps quotients as fractions.
inverse :: Cyclo -> Maybe Cyclo
inverse x@(Cyclo a) = case Map.toList a of
  []                  -> error "Division by zero"
  [(q, c)]            -> Just (sumOf [(-q, 1 / c)])
  _ | n `div` 2 <= 64 -> (y *) <$> inverse (x * y)
    | otherwise       -> Nothing
  where n = 2 * foldr (lcm . denominator) 1 (Map.keys a)
        m = n `div` maximum (primes n)
        y = product [ galois k x | k <- [1 + m, 1 + 2*m .. n], gcd k n == 1 ]

-- | The pairs (q, c) of the normal form Σ c·e^{iπq}.
coefficients :: Cyclo -> [(Rational, Rational)]
coefficients (Cyclo a) = Map.toList a

-- | The automorphism of ℚ(ζₙ) that raises the roots of unity to the k'th power,
--   for a k that is coprime to n. It maps a number to a Galois conjugate.
galois :: Integer -> Cyclo -> Cyclo
galois k (Cyclo a) = sumOf [ (fromInteger k * q, c) | (q, c) <- Map.toList a ]

-- | The adjoint of a number is its complex conjugate.
instance HasAdjoint Cyclo where adj = galois (-1)

-- | The number as a rational, if it is one.
asRational :: Cyclo -> Maybe Rational
asRational (Cyclo a) = case Map.toList a of
  []       -> Just 0
  [(0, c)] -> Just c
  _        -> Nothing


--------------------------------------------------------------------------------
-- The values of real numbers
--------------------------------------------------------------------------------

-- | A real number equals its real part Σ c·cos(πq). These are the pairs (q, c),
--   with q in [0,1/2), because cos(πq) = −cos(π(1−q)).
cosines :: Cyclo -> [(Rational, Rational)]
cosines (Cyclo a) = Map.toList $ Map.filter (/= 0) $ Map.fromListWith (+)
  [ if q < 1/2 then (q, c) else (1 - q, -c) | (q, c) <- Map.toList a, q /= 1/2 ]

-- | The value of a real number, with a relative error below 2^-80.
--
--   The terms c·cos(πq) can nearly cancel. The cosines are therefore computed
--   with more and more bits, until the sum is large beside their errors. That
--   happens for every number but 0. A rational number is its own value, so 0 is
--   recognized before anything is rounded.
rounded :: Cyclo -> Rational
rounded x
  | Just r <- asRational x = r
  | otherwise = head [ v | bits <- iterate (*2) 100, let v = value bits, abs v > scale / 2^(bits - 80) ]
  where
    terms      = cosines x
    scale      = sum [ abs c | (_, c) <- terms ]
    value bits = sum [ c * cosine q | (q, c) <- terms ]
      where cosine = cosineTo bits

-- | cos(πq) for q in [0,1), with an error below 2^-bits. It is the power series
--   of the cosine in fixed-point arithmetic: the integer k stands for k/one.
cosineTo :: Int -> Rational -> Rational
cosineTo bits = cosine
  where
    cosine q = sum (takeWhile (/= 0) (scanl next one [1..])) % one
      where next term k = -(term * x * x) `quot` (one * one * (2*k - 1) * (2*k))
            x           = piOne * numerator q `div` denominator q
    piOne    = 16 * arctan 5 - 4 * arctan 239     -- Machin's formula for π
    arctan n = sum (takeWhile (/= 0) [ (-1)^k * one `quot` ((2*k + 1) * n^(2*k + 1)) | k <- [0..] ])  -- of 1/n
    one      = 2^(bits + 16) :: Integer


--------------------------------------------------------------------------------
-- Prime numbers
--------------------------------------------------------------------------------

-- | The p-part of q = a/(pᵏm), where p does not divide m. If um + vpᵏ = 1, then
--   q = au/pᵏ + av/m, and the p-part is the first of the two, modulo 1.
partOf :: Integer -> Rational -> Rational
partOf p q = (numerator q * u) `mod` pk % pk
  where (pk, m) = split p (denominator q)
        (u, _)  = bezout m pk

-- | Two integers (u, v) with ua + vb = gcd a b.
bezout :: Integer -> Integer -> (Integer, Integer)
bezout _ 0 = (1, 0)
bezout a b = (v, u - a `div` b * v)
  where (u, v) = bezout b (a `mod` b)

-- | n = pᵏ·m, where p does not divide m.
split :: Integer -> Integer -> (Integer, Integer)
split p n
  | n `mod` p == 0 = let (pk, m) = split p (n `div` p) in (p * pk, m)
  | otherwise      = (1, n)

-- | The primes up to 2·`limit` that divide n, in increasing order.
primes :: Integer -> [Integer]
primes = divisors smallPrimes
  where
    divisors (p : ps) n
      | n == 1         = []
      | n `mod` p == 0 = p : divisors ps (snd (split p n))
      | otherwise      = divisors ps n
    divisors [] _      = []

smallPrimes :: [Integer]
smallPrimes = [ n | n <- [2 .. 2 * limit], and [ n `mod` d /= 0 | d <- takeWhile (\d -> d*d <= n) [2..] ] ]
