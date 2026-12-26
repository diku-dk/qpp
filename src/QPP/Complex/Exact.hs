-- | Exact complex and real numbers with square roots.
--
--   The amplitudes of a circuit are cyclotomic numbers ("QPP.Cyclo"). The length
--   of a state is the square root of a cyclotomic number, and it need not be one
--   itself. A number here is therefore a cyclotomic number, or a + b√d for a real
--   number d > 0 that was built before it. Then a, b and d can have roots too:
--   the numbers are in a tower of quadratic extensions of a cyclotomic field.
--
--   In a quadratic extension, numbers are multiplied and divided by the formulas
--
--   >  (a + b√d)(x + y√d) = (ax + byd) + (ay + bx)√d
--   >  1/(a + b√d)        = (a − b√d) / (a² − b²d)
--
--   A number can be written in several ways, as √2·√3 and √6. We leave them as
--   they are, and compare numbers by their values: see `realValue`.
--
--   This module defines the same names as "QPP.Complex", its floating-point
--   counterpart. Only `toDouble` rounds.
module QPP.Complex.Exact
  ( ComplexT, RealT, pattern (:+), realPart, imagPart, magnitude
  , cisPi, cosPi, toDouble, realValue
  ) where

import Data.List (intercalate, maximumBy)
import Data.Ratio (numerator, denominator)
import QPP.Cyclo
import QPP.Algebra (HasAdjoint(..))
import qualified QPP.Algebra as Algebra

-- | @Quad d a b@ is a + b√d. The roots in d, a and b come before √d in the
--   order `spelling`.
data ComplexT = Base !Cyclo | Quad !RealT !ComplexT !ComplexT

-- | A complex number that is equal to its conjugate.
newtype RealT = Real ComplexT

-- | The root of unity e^{iπq}, and its real part cos(πq).
cisPi :: Rational -> ComplexT
cisPi = Base . rootOfUnity

cosPi :: Rational -> RealT
cosPi = realPart . cisPi


--------------------------------------------------------------------------------
-- Arithmetic
--------------------------------------------------------------------------------

instance Num ComplexT where
  Base x + Base y = Base (x + y)
  u + v           = quad d (a + x) (b + y)
    where (d, (a, b), (x, y)) = overRoot u v
  Base x * Base y = Base (x * y)
  u * v           = quad d (a*x + b*y * fromReal d) (a*y + b*x)
    where (d, (a, b), (x, y)) = overRoot u v
  negate (Base x)     = Base (-x)
  negate (Quad d a b) = Quad d (-a) (-b)
  fromInteger         = Base . fromInteger
  abs                 = fromReal . magnitude
  signum z            = if z == 0 then 0 else z / abs z

-- | If a² = b²d, then a + b√d is either 0 or 2a.
instance Fractional ComplexT where
  fromRational    = Base . fromRational
  Base x / Base y = Base (x / y)
  u / v           = u * recip v
  recip (Base x)  = Base (recip x)
  recip z@(Quad d a b)
    | n /= 0      = quad d (a / n) (-b / n)
    | z /= 0      = recip (2 * a)
    | otherwise   = error "Division by zero"
    where n = a*a - b*b * fromReal d

-- | Two numbers u = a + b√d and v = x + y√d, as (d, (a, b), (x, y)). We take the
--   last root of the two. A number without that root has the factor 0 on it.
overRoot :: ComplexT -> ComplexT -> (RealT, (ComplexT, ComplexT), (ComplexT, ComplexT))
overRoot u v = (d, parts u, parts v)
  where
    d = maximumBy order [ e | Quad e _ _ <- [u, v] ]
    parts (Quad e a b) | order e d == EQ = (a, b)
    parts z                              = (z, 0)
    order (Real x) (Real y) = spelling x y

-- | The order of numbers as expressions, not by value. The radicand is compared
--   first, so an expression comes after every radicand in it.
spelling :: ComplexT -> ComplexT -> Ordering
spelling (Base x)            (Base y)            = compare x y
spelling (Base _)            _                   = LT
spelling _                   (Base _)            = GT
spelling (Quad (Real d) a b) (Quad (Real e) x y) = spelling d e <> spelling a x <> spelling b y

-- | a + b√d, without the root if b is 0, and with the check of its size.
quad :: RealT -> ComplexT -> ComplexT -> ComplexT
quad _ a (Base 0) = a
quad d a b        = within (count z) z
  where z = Quad d a b
        count (Base x)            = size x
        count (Quad (Real e) x y) = count e + count x + count y

-- | The adjoint of a number is its complex conjugate. The roots are real.
instance HasAdjoint ComplexT where
  adj (Base x)     = Base (adj x)
  adj (Quad d a b) = Quad d (adj a) (adj b)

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

realPart, imagPart, magnitude :: ComplexT -> RealT
realPart z  = Real ((z + adj z) / 2)
imagPart z  = Real ((adj z - z) * i / 2)
magnitude z = sqrt (realPart (adj z * z))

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

-- | The value of a number, with a relative error far below that of a `Double`.
--   So it has the right sign, and it is 0 only for the number 0.
--
--   A sum of two terms with the same sign keeps the relative error of the
--   terms. If a and b√d have opposite signs we use that
--
--   >  a + b√d = (a² − b²d) / (a − b√d)
--
--   The denominator is a sum with equal signs, and the numerator has one root
--   less.
realValue :: RealT -> Rational
realValue (Real (Base x)) = rounded x
realValue (Real (Quad d a b))
  | u * v >= 0 = u + v
  | otherwise  = realValue (Real (a*a - b*b * fromReal d)) / (u - v)
  where
    u = realValue (Real a)
    v = realValue (Real b) * rootOf (realValue d)
    -- √(n/m) = √(nm)/m, with 100 bits after the point of √(nm) >= 1.
    rootOf r = fromInteger (floorRoot (numerator r * denominator r * 4^bits)) / fromInteger (denominator r * 2^bits)
    bits     = 100 :: Int

toDouble :: RealT -> Double
toDouble = fromRational . realValue

instance Eq RealT where
  x == y = realValue (x - y) == 0

instance Ord RealT where
  compare x y = compare (realValue (x - y)) 0

instance Eq ComplexT where
  Base x == Base y = x == y
  u == v           = realPart u == realPart v && imagPart u == imagPart v


--------------------------------------------------------------------------------
-- Square roots
--------------------------------------------------------------------------------

-- | Every positive real number has a root. The root of a fraction n/m is
--   √(nm)/m.
instance Floating RealT where
  sqrt x
    | x < 0     = error "A negative number has no real square root"
    | x == 0    = 0
    | Real (Base c) <- x, Just r <- asRational c
                = integerRoot (numerator r * denominator r) / fromInteger (denominator r)
    | otherwise = Real (Quad x 0 1)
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

-- | √n for an integer n > 0. Small prime factors get a root each, so √12 is
--   2√3 and √15 is √3·√5. √2 is the cyclotomic number 2cos(π/4), which
--   keeps the amplitudes of circuits cyclotomic.
integerRoot :: Integer -> RealT
integerRoot n
  | k*k == n  = fromInteger k
  | n == 2    = 2 * cosPi (1/4)
  | otherwise = case [ p | p <- [2..100], p*p <= n, n `mod` p == 0 ] of
      p : _ | n `mod` (p*p) == 0 -> fromInteger p * integerRoot (n `div` (p*p))
            | otherwise          -> integerRoot p * integerRoot (n `div` p)
      []                         -> Real (Quad (fromInteger n) 0 1)
  where k = floorRoot n

-- | The integer part of √n, by Newton's method from above.
floorRoot :: Integer -> Integer
floorRoot n = until (\k -> k*k <= n) (\k -> (k + n `div` k) `div` 2) n


--------------------------------------------------------------------------------
-- Printing
--------------------------------------------------------------------------------

-- | An expression that can be pasted back: @1/2 - 1/3*cosPi(1/8)*sqrt(3)@.
instance Show RealT where
  showsPrec p x = case terms x of
      []     -> showString "0"
      t : ts -> showParen (p > 7 || p > 6 && (negative t || not (null ts))) $ showString $
                  (if negative t then "-" else "") ++ term t ++ concatMap signed ts
    where
      negative (c, _)   = c < 0
      signed t          = (if negative t then " - " else " + ") ++ term t
      term (c, factors) = intercalate "*" ([ fraction (abs c) | abs c /= 1 || null factors ] ++ factors)

-- | A number as a sum of products: each a rational number and its other factors.
terms :: RealT -> [(Rational, [String])]
terms (Real (Quad d a b)) = terms (Real a) ++ [ (c, factors ++ ["sqrt(" ++ show d ++ ")"])
                                              | (c, factors) <- terms (Real b) ]
terms (Real (Base x))     = [ term q c | (q, c) <- cosines x ]
  where term q c | q == 0    = (c, [])
                 | q == 1/4  = (c / 2, ["sqrt(2)"])
                 | otherwise = (c, ["cosPi(" ++ fraction q ++ ")"])

fraction :: Rational -> String
fraction r = show (numerator r) ++ (if denominator r == 1 then "" else "/" ++ show (denominator r))

instance Show ComplexT where
  showsPrec p (a :+ b)
    | b == 0    = showsPrec p a
    | otherwise = showParen (p > 6) (showsPrec 7 a . showString " :+ " . showsPrec 7 b)
