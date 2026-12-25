-- | Exact complex numbers: finite sums of phases, Σ c·e^{iπq}, with rational
--   c and q. Mathematicians call them the cyclotomic numbers.
--
--   They are the amplitudes of circuits whose angles are rational multiples
--   of π. They are added, multiplied, divided, conjugated and compared
--   without rounding.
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
--   This module defines the same names as "QPP.Complex", its floating-point
--   counterpart. Amplitudes are exact, and what is observed of them
--   (`realPart`, `imagPart`, `magnitude`) is a rounded `RealT`.
module QPP.Cyclo
  ( ComplexT, pattern (:+), realPart, imagPart, magnitude, cisPi
  , Cyclo, asRational, realValue
  ) where

import qualified Data.Complex as Double
import Data.List (foldl')
import qualified Data.Map.Strict as Map
import Data.Map.Strict (Map)
import Data.Ratio ((%), numerator, denominator)
import QPP.Syntax (RealT, HasAdjoint(..))

newtype Cyclo = Cyclo (Map Rational Rational) deriving Eq

type ComplexT = Cyclo


--------------------------------------------------------------------------------
-- Phases and their sums
--------------------------------------------------------------------------------

-- | The phase e^{iπq}.
cisPi :: Rational -> Cyclo
cisPi q = sumOf [(q, 1)]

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

-- | The one limit on exact numbers. Sums are checked in `collect`, and a
--   division is checked before it starts.
within :: Integral n => n -> a -> a
within size x
  | size <= 4096 = x
  | otherwise    = error "Cyclo: an exact number has more than 4096 phases. \
                         \Use angles with smaller denominators."


--------------------------------------------------------------------------------
-- Arithmetic
--------------------------------------------------------------------------------

instance Num Cyclo where
  Cyclo a + Cyclo b = collect (Map.toList a ++ Map.toList b)
  Cyclo a * Cyclo b = sumOf [ (p + q, c * d) | (p, c) <- Map.toList a, (q, d) <- Map.toList b ]
  negate (Cyclo a)  = Cyclo (Map.map negate a)
  fromInteger n     = fromRational (fromInteger n)
  abs x             = sqrt (adj x * x)
  signum x          = if x == 0 then 0 else x / abs x

-- | 1/x is found by rationalizing the denominator, as in
--   1/(a + b√2) = (a − b√2) / (a² − 2b²). With n the order of the phases of x
--   and p a prime that divides n, y is the product of the other conjugates of
--   x over the phases of order n/p, and x·y is a sum of those phases.
--
--   1/x can have up to n/2 phases. This is checked first, because the
--   coefficients of x·y get twice as long in every step: with an angle that
--   was a `Double`, n is about 2^55, and the 55 steps would never end.
instance Fractional Cyclo where
  fromRational c = sumOf [(0, c)]
  recip x@(Cyclo a) = case Map.toList a of
    []       -> error "Cyclo: division by zero"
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

-- | The square root of a rational is a sum of phases, by Gauss's sum. The root
--   of another number may be one, as √(2+√2) = 2cos(π/8) is, or not, as
--   √(1+√2) is not; `sqrt` takes rational numbers only. The other functions of
--   this class are not supported, because their values are in general not sums
--   of phases. Write a phase as @cisPi q@.
instance Floating Cyclo where
  sqrt x = case asRational x of
    Just r | r < 0     -> cisPi (1/2) * sqrt (-x)
           | r == 0    -> 0
           | otherwise -> root (numerator r * denominator r) / fromInteger (denominator r)
    Nothing            -> error ("Cyclo: sqrt takes rational numbers only, not " ++ show x)
    where
      root 1 = 1
      root n | n `mod` (p*p) == 0 = fromInteger p * root (n `div` (p*p))
             | otherwise          = gauss p * root (n `div` p)
        where p = head (primes n)
      -- For an odd prime p, Σ e^{2πik²/p} over 0 <= k < p is √p if p = 1 modulo
      -- 4, and i√p if p = 3 modulo 4. The quarter turn takes the i away.
      gauss 2 = cisPi (1/4) + cisPi (-1/4)
      gauss p = sumOf [ (2*k*k % p - quarter, 1) | k <- [0 .. p-1] ]
        where quarter = if p `mod` 4 == 3 then 1/2 else 0
  pi    = unsupported "pi" ()
  exp   = unsupported "exp";    log   = unsupported "log"
  sin   = unsupported "sin";    asin  = unsupported "asin"
  cos   = unsupported "cos";    acos  = unsupported "acos"
  tan   = unsupported "tan";    atan  = unsupported "atan"
  sinh  = unsupported "sinh";   asinh = unsupported "asinh"
  cosh  = unsupported "cosh";   acosh = unsupported "acosh"
  tanh  = unsupported "tanh";   atanh = unsupported "atanh"

unsupported :: String -> a -> b
unsupported f _ = error ("Cyclo: exact numbers do not support " ++ f ++ ". Write the phase e^(iπq) as cisPi q.")


--------------------------------------------------------------------------------
-- Real and imaginary parts
--------------------------------------------------------------------------------

-- | The number a + ib. A `RealT` is a binary fraction, and is taken at that
--   value. As a pattern, @a :+ b@ gives the rounded parts of a number.
pattern (:+) :: RealT -> RealT -> Cyclo
pattern a :+ b <- ((\x -> (realPart x, imagPart x)) -> (a, b))
  where a :+ b = fromRational (toRational a) + cisPi (1/2) * fromRational (toRational b)
{-# COMPLETE (:+) #-}

infix 6 :+

realPart, imagPart, magnitude :: Cyclo -> RealT
realPart x         = fromRational (realValue x)
imagPart x         = realPart (cisPi (-1/2) * x)
magnitude (a :+ b) = Double.magnitude (a Double.:+ b)

-- | The real part of a number, rounded to a relative error below 2^-60.
--
--   It is a sum Σ c·cos(πq) whose terms can nearly cancel. The cosines are
--   therefore computed with more and more bits, until the sum is large beside
--   their errors. That happens for every number but 0, and 0 is recognized
--   before anything is rounded.
realValue :: Cyclo -> Rational
realValue x
  | real == 0 = 0
  | otherwise = head [ v | bits <- iterate (*2) 80, let v = rounded bits, abs v > size / 2^(bits - 60) ]
  where
    real@(Cyclo a) = (x + adj x) / 2
    size           = sum (Map.map abs a)
    rounded bits   = sum [ c * cosine q | (q, c) <- Map.toList a ]
      where cosine = cosPi bits

-- | cos(πq) for q in [0,1), with an error below 2^-bits. It is the power series
--   of the cosine in fixed-point arithmetic: the integer k stands for k/one.
cosPi :: Int -> Rational -> Rational
cosPi bits = cosine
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

-- | The primes that divide n, in increasing order.
primes :: Integer -> [Integer]
primes 1 = []
primes n = p : primes (snd (split p n))
  where p = head ([ d | d <- takeWhile (\d -> d*d <= n) [2..], n `mod` d == 0 ] ++ [n])


--------------------------------------------------------------------------------
-- Printing
--------------------------------------------------------------------------------

-- | An expression that can be pasted back: @1/2*cisPi(1/4) - 1/2*cisPi(3/4)@.
instance Show Cyclo where
  showsPrec d (Cyclo a) = case Map.toList a of
      []     -> showString "0"
      t : ts -> showParen (d > 6) $ showString $
                  (if snd t < 0 then "-" else "") ++ term t ++ concatMap signed ts
    where signed t       = (if snd t < 0 then " - " else " + ") ++ term t
          term (0, c)    = fraction (abs c)
          term (q, c)    = (if abs c == 1 then "" else fraction (abs c) ++ "*") ++ "cisPi(" ++ fraction q ++ ")"
          fraction r     = show (numerator r) ++ (if denominator r == 1 then "" else "/" ++ show (denominator r))
