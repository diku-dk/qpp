-- | Finite sums of phases, Σ c·e^{iπq}, with rational c and q. Mathematicians
--   call them the cyclotomic numbers.
--
--   They are the amplitudes of circuits whose angles are rational multiples
--   of π. They are added, multiplied, divided, conjugated and compared
--   without rounding. "QPP.Complex.Exact" adds square roots to them.
--
--   A number is stored as its sum: a map from each q to its c. Phases multiply
--   by adding their angles, so numbers multiply as polynomials do. The one
--   difficulty is that a number can be written as a sum in many ways, because
--
--   >  e^{iπ(q+1)} = −e^{iπq}                                 half a turn
--   >  Σ_{d=0}^{p-1} e^{iπ(q + 2d/p)} = 0 for an odd prime p  a regular p-gon
--
--   `sumOf` uses the first rule to bring q into [0,1), and the second to write
--   the last corner of every p-gon as minus the sum of the others.
--
--   The phases that remain are linearly independent over the rationals, so two
--   numbers are equal exactly when their maps are. To see this, take the
--   angles with denominators that divide n. There are n of them in [0,1), and
--   for each odd prime p that divides n we keep the fraction 1 − 1/p of them.
--   That leaves φ(2n) phases. By the two rules they span all the sums of
--   phases of order 2n, a space of dimension φ(2n), so they are a basis of it.
--   Whether a phase is kept does not depend on n.
--
--   We use the second rule for the primes up to 8192 only, so we need not find
--   the large factors of a denominator. A number has at most 4096 phases. The
--   difference of two numbers then has at most 8192, too few for all corners
--   of a larger polygon, so the rule could not make it 0.
module QPP.Cyclo
  ( Cyclo, phase, asRational, cosines, rounded, size, within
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
-- Phases and their sums
--------------------------------------------------------------------------------

-- | The phase e^{iπq}.
phase :: Rational -> Cyclo
phase q = sumOf [(q, 1)]

-- | The number Σ c·e^{iπq} with the pairs (q, c).
sumOf :: [(Rational, Rational)] -> Cyclo
sumOf terms = collect [ halfTurns r c | (q, c) <- terms, r <- corners q ]
  where
    corners q     = foldr (concatMap . polygon) [q] (filter odd (primes (denominator q)))
    halfTurns r c = let n = floor r :: Integer in (r - fromInteger n, if even n then c else -c)

-- | The angle q, or the angles of minus the other corners of its p-gon if q is
--   the last corner. A minus sign is half a turn.
polygon :: Integer -> Rational -> [Rational]
polygon p q
  | partOf p q < 1 - 1 % p = [q]
  | otherwise              = [ q + 1 + 2 * d % p | d <- [1 .. p-1] ]

-- | The same as `sumOf`, for angles that the two rules leave as they are. The
--   size is checked while the terms are added up, before some of them cancel.
collect :: [(Rational, Rational)] -> Cyclo
collect = Cyclo . Map.filter (/= 0) . foldl' add Map.empty
  where add terms (q, c) = within (Map.size terms + 1) (Map.insertWith (+) q c terms)

-- | The number of phases in the sum.
size :: Cyclo -> Int
size (Cyclo a) = Map.size a

-- | The one limit on exact numbers. It is checked while a sum is added up,
--   before a division starts, and when a number gets a new square root.
within :: Integral n => n -> a -> a
within phases x
  | toInteger phases <= limit = x
  | otherwise = error ("An exact number has more than " ++ show limit ++ " phases. \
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
  fromInteger n     = fromRational (fromInteger n)
  abs               = error "Cyclo: an absolute value need not be a sum of phases"
  signum            = error "Cyclo: a sign need not be a sum of phases"

-- | 1/x is found by rationalizing the denominator, as in
--   1/(a + b√2) = (a − b√2) / (a² − 2b²). With n the order of the phases of x
--   and p a prime that divides n, y is the product of the other conjugates of
--   x over the phases of order n/p, and x·y is a sum of those phases.
--
--   1/x can have up to n/2 phases. This is checked first, because the
--   coefficients of x·y get twice as long in every step: with an angle that
--   was a `Double`, n is about 2^55, and the 55 steps would never end. But x/x
--   is 1 for every x, and that is how a normalized state gets the length 1.
instance Fractional Cyclo where
  fromRational c = sumOf [(0, c)]
  x / y
    | x == y && y /= 0 = 1
    | otherwise        = x * recip y
  recip x@(Cyclo a) = case Map.toList a of
    []       -> error "Division by zero"
    [(q, c)] -> sumOf [(-q, 1 / c)]
    _        -> within (n `div` 2) (y * recip (x * y))
    where n = 2 * foldr (lcm . denominator) 1 (Map.keys a)
          m = n `div` maximum (primes n)
          y = product [ power k x | k <- [1 + m, 1 + 2*m .. n], gcd k n == 1 ]

-- | Raise every phase of a number to the k'th power. For a k without common
--   factors with the orders of the phases this respects + and ×: it is a
--   conjugate of the number.
power :: Integer -> Cyclo -> Cyclo
power k (Cyclo a) = sumOf [ (fromInteger k * q, c) | (q, c) <- Map.toList a ]

-- | The adjoint of a number is its complex conjugate.
instance HasAdjoint Cyclo where adj = power (-1)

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
--   happens for every number but 0, and 0 is recognized before anything is
--   rounded.
rounded :: Cyclo -> Rational
rounded x
  | x == 0    = 0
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
