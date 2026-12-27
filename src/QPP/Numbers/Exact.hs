-- | Exact complex and real numbers with square roots.
--
--   A number is a fraction u/d of two cyclotomic numbers with square roots, with
--   d > 0. "QPP.Numbers.Exact.Radical" has the numbers u and d, which are added
--   and multiplied, and "QPP.Numbers.Exact.Fraction" has the rules for their
--   fractions. Here they become the numbers of a backend: this module defines
--   the same names as "QPP.Numbers.Floating", its floating-point counterpart.
--
--   Arithmetic leaves a number as it is. It is simplified when it is printed
--   (see `Show`), and two numbers are compared by their values, however they
--   are written. Only `toDouble` rounds.
module QPP.Numbers.Exact
  ( ComplexT, RealT, pattern (:+), realPart, imagPart, magnitude
  , cisPi, cosPi, toDouble, realValue
  ) where

import Data.List (minimumBy)
import Data.Ord (comparing)
import QPP.Algebra (HasAdjoint(..))
import qualified QPP.Algebra as Algebra
import QPP.Numbers.Exact.Cyclo (rational, rootOfUnity)
import QPP.Numbers.Exact.Fraction
import QPP.Numbers.Exact.Radical

type ComplexT = Fraction Radical

-- | A complex number that is equal to its conjugate.
newtype RealT = Real ComplexT

-- | The root of unity e^{iπq}, and its real part cos(πq).
cisPi :: Rational -> ComplexT
cisPi q = Base (rootOfUnity q) :/ 1

cosPi :: Rational -> RealT
cosPi = realPart . cisPi


--------------------------------------------------------------------------------
-- Arithmetic
--------------------------------------------------------------------------------

instance Num ComplexT where
  (+)           = jointly (+)
  (*)           = bilinear (*)
  negate        = linear negate
  fromInteger n = fromInteger n :/ 1
  abs           = fromReal . magnitude
  signum z      = if z == 0 then 0 else z / abs z

-- | 1/z = z̄/|z|². A real z is only turned over, so dividing by a length
--   multiplies nothing out.
instance Fractional ComplexT where
  fromRational r = Base (rational r) :/ 1
  recip (z :/ d)
    | isZero z    = error "Division by zero"
    | z /= adj z  = (d * adj z) `over` (z * adj z)
    | value z > 0 = d `over` z
    | otherwise   = negate d `over` negate z

instance Algebra.ComplexNumber ComplexT where
  type Realnum ComplexT = RealT
  complex  = (:+)
  realPart = realPart
  cisPi    = cisPi

-- | The absolute value and the sign of a real number are not those of
--   `ComplexT`, which take a root.
instance Num RealT where
  Real x + Real y = Real (x + y)
  Real x * Real y = Real (x * y)
  negate (Real x) = Real (-x)
  fromInteger     = Real . fromInteger
  abs x           = max x (-x)
  signum          = fromRational . signum . realValue

instance Fractional RealT where
  fromRational    = Real . fromRational
  Real x / Real y = Real (x / y)


--------------------------------------------------------------------------------
-- Real and imaginary parts
--------------------------------------------------------------------------------

fromReal :: RealT -> ComplexT
fromReal (Real x) = x

-- | The denominator is positive, so these are the parts and the absolute value
--   of the numerator, over it.
realPart, imagPart, magnitude :: ComplexT -> RealT
realPart  (z :/ d) = Real (re z `over` d)
imagPart  (z :/ d) = Real (im z `over` d)
magnitude (z :/ d) = Real (root (adj z * z) `over` d)

i :: ComplexT
i = cisPi (1/2)

-- | The number a + ib, as an expression or as a pattern.
pattern (:+) :: RealT -> RealT -> ComplexT
pattern a :+ b <- ((\z -> (realPart z, imagPart z)) -> (a, b))
  where a :+ b = fromReal a + i * fromReal b
{-# COMPLETE (:+) #-}

infix 6 :+


--------------------------------------------------------------------------------
-- Comparison and rounding
--------------------------------------------------------------------------------

-- | The value of a number, with a relative error far below that of a `Double`:
--   see `value`. So it has the right sign, and it is 0 only for the number 0.
realValue :: RealT -> Rational
realValue (Real (u :/ d)) = value u / value d

toDouble :: RealT -> Double
toDouble = fromRational . realValue

-- | u/d = v/e when e·u − d·v is 0.
instance Eq ComplexT where
  a == b = isZero (u - v) where (u, v, _) = common a b

instance Eq RealT where
  Real x == Real y = x == y

-- | The denominators are positive, so u/d and v/e are ordered as e·u and d·v.
instance Ord RealT where
  compare (Real a) (Real b) = compare (value (u - v)) 0 where (u, v, _) = common a b


--------------------------------------------------------------------------------
-- Square roots
--------------------------------------------------------------------------------

-- | Every positive real number has a root, and √(u/d) = √u / √d.
instance Floating RealT where
  sqrt (Real (u :/ d))
    | value u < 0 = error "A negative number has no real square root"
    | otherwise   = Real (root u `over` root d)
  pi    = unsupported;  exp   = unsupported;  log   = unsupported
  sin   = unsupported;  cos   = unsupported;  sinh  = unsupported;  cosh  = unsupported
  asin  = unsupported;  acos  = unsupported;  asinh = unsupported;  acosh = unsupported
  atan  = unsupported;  atanh = unsupported

-- | The principal root: if z = (x + iy)², then |z| = x² + y² and the real part
--   of z is x² − y².
instance Floating ComplexT where
  sqrt z@(a :+ b)
    | b == 0    = if a < 0 then 0 :+ sqrt (-a) else sqrt a :+ 0
    | otherwise = sqrt ((r + a) / 2) :+ signum b * sqrt ((r - a) / 2)
    where r = magnitude z
  pi    = unsupported;  exp   = unsupported;  log   = unsupported
  sin   = unsupported;  cos   = unsupported;  sinh  = unsupported;  cosh  = unsupported
  asin  = unsupported;  acos  = unsupported;  asinh = unsupported;  acosh = unsupported
  atan  = unsupported;  atanh = unsupported

-- | The values of these functions are in general not exact numbers.
unsupported :: a
unsupported = error "Exact numbers have sqrt, but not pi, exp, log, ** or the trigonometric functions. \
                    \Write e^(iπq) as cisPi q, cos(πq) as cosPi q, and powers with ^."


--------------------------------------------------------------------------------
-- Printing
--------------------------------------------------------------------------------

instance Show RealT where
  showsPrec p (Real z) = showsPrec p z

-- | An expression that can be pasted back: @1/2 - 1/3*cosPi(1/8)*sqrt(3)@.
--
--   This is where a number is simplified. A fraction is printed with integer
--   coefficients that have no common factor. If the quotient can be written out
--   (see `reciprocal`) and that is no longer, it is printed so:
--   (1 + √2)/(2 + √2) as @1/2*sqrt(2)@, but 1/(3 + 2cos(π/8)) as it is.
instance Show ComplexT where
  showsPrec p (u :/ d)
    | d == 1    = showsPrec p u
    | otherwise = showString (minimumBy (comparing length) (writtenOut ++ [fraction]))
    where
      writtenOut = [ showsPrec p (u * y) "" | Just y <- [reciprocal d] ]
      fraction   = showParen (p > 7) (showsPrec 7 (times (1 / c) u) . showChar '/' . showsPrec 8 (times (1 / c) d)) ""
      c          = content (rationals u ++ rationals d)
