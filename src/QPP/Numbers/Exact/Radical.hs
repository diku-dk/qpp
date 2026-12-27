-- | Cyclotomic numbers with square roots: the numerators and denominators of
--   the exact numbers.
--
--   The amplitudes of a circuit are cyclotomic numbers
--   ("QPP.Numbers.Exact.Cyclo"). The length of a state is the square root of a
--   cyclotomic number, and it need not be one itself. A `Radical` is therefore
--   a cyclotomic number, or a + b√d for a real number d > 0 that was built
--   before it. Then a, b and d can have roots too: the numbers are in a tower
--   of quadratic extensions of a cyclotomic field.
--
--   In a quadratic extension, numbers are multiplied by the formula
--
--   >  (a + b√d)(x + y√d) = (ax + byd) + (ay + bx)√d
--
--   The numbers here are added and multiplied, and not divided: they form a
--   ring. Their quotients are the fractions of "QPP.Numbers.Exact.Fraction".
--
--   A number can be written in several ways, as √2·√3 and √6. We leave them as
--   they are. `==` compares how two numbers are written, and `isZero` and
--   `value` say what a number is.
module QPP.Numbers.Exact.Radical
  ( Radical(..), times, re, im, count, isZero, value, root, reciprocal, leading
  , rationals, content
  ) where

import Data.List (intercalate)
import Data.Ratio ((%), numerator, denominator)
import QPP.Algebra (HasAdjoint(..))
import QPP.Numbers.Exact.Cyclo

-- | @Quad d a b@ is a + b√d. The derived order is that of expressions, not of
--   values. It compares the radicand first, so an expression comes after every
--   radicand in it: the roots in d, a and b come before √d.
data Radical = Base !Cyclo | Quad !Radical !Radical !Radical deriving (Eq, Ord)


--------------------------------------------------------------------------------
-- Arithmetic
--------------------------------------------------------------------------------

-- | A sum with 0 and a product with 0 or 1 are not computed. So a number times
--   1 is written as it was, which the fractions rely on.
instance Num Radical where
  Base x + Base y = Base (x + y)
  u + v
    | u == 0    = v
    | v == 0    = u
    | otherwise = quad d (a + x) (b + y)
    where (d, (a, b), (x, y)) = overRoot u v
  Base x * Base y = Base (x * y)
  u * v
    | u == 0 || v == 0 = 0
    | u == 1           = v
    | v == 1           = u
    | otherwise        = quad d (a*x + b*y*d) (a*y + b*x)
    where (d, (a, b), (x, y)) = overRoot u v
  negate (Base x)     = Base (-x)
  negate (Quad d a b) = Quad d (-a) (-b)
  fromInteger         = Base . fromInteger
  abs                 = error "Radical: the absolute value is that of ComplexT"
  signum              = error "Radical: the sign is that of ComplexT"

-- | Two numbers u = a + b√d and v = x + y√d, as (d, (a, b), (x, y)). We take the
--   last root of the two. A number without that root has the factor 0 on it.
overRoot :: Radical -> Radical -> (Radical, (Radical, Radical), (Radical, Radical))
overRoot u v = (d, parts u, parts v)
  where
    d = maximum [ e | Quad e _ _ <- [u, v] ]
    parts (Quad e a b) | e == d = (a, b)
    parts z                     = (z, 0)

-- | a + b√d, without the root if b is 0, and with the check of its size.
quad :: Radical -> Radical -> Radical -> Radical
quad _ a (Base 0) = a
quad d a b        = within (count z) z where z = Quad d a b

-- | The number of rational coefficients in a number.
count :: Radical -> Int
count (Base x)     = size x
count (Quad d a b) = count d + count a + count b

-- | The adjoint of a number is its complex conjugate. The roots are real.
instance HasAdjoint Radical where
  adj (Base x)     = Base (adj x)
  adj (Quad d a b) = Quad d (adj a) (adj b)

-- | A rational number times a number.
times :: Rational -> Radical -> Radical
times c x = Base (rational c) * x

-- | The real and the imaginary part.
re, im :: Radical -> Radical
re z = times (1/2) (z + adj z)
im z = times (1/2) ((adj z - z) * Base (rootOfUnity (1/2)))

-- | 1/z written out, if the cyclotomic numbers in it allow that: see `inverse`.
--   In a quadratic extension,
--
--   >  1/(a + b√d) = (a − b√d) / (a² − b²d)
--
--   If a² = b²d, then a + b√d is 2a, because it is not 0.
reciprocal :: Radical -> Maybe Radical
reciprocal (Base x) = Base <$> inverse x
reciprocal (Quad d a b)
  | isZero n  = reciprocal (2 * a)
  | otherwise = (\m -> quad d (a * m) (-b * m)) <$> reciprocal n
  where n = a*a - b*b*d

-- | The first coefficient of a number that is not written as 0.
leading :: Radical -> Rational
leading (Base x)                = snd (head (coefficients x))
leading (Quad _ a b) | a == 0    = leading b
                     | otherwise = leading a


--------------------------------------------------------------------------------
-- Values
--------------------------------------------------------------------------------

-- | The value of a real number, with a relative error far below that of a
--   `Double`. So it has the right sign, and it is 0 only for the number 0.
--
--   A sum of two terms with the same sign keeps the relative error of the
--   terms. If a and b√d have opposite signs we use that
--
--   >  a + b√d = (a² − b²d) / (a − b√d)
--
--   The denominator is a sum with equal signs, and the numerator has one root
--   less.
value :: Radical -> Rational
value (Base x) = rounded x
value (Quad d a b)
  | u * v >= 0 = u + v
  | otherwise  = value (a*a - b*b*d) / (u - v)
  where
    u = value a
    v = value b * rootOf (value d)
    -- √(n/m) = √(nm)/m, with 100 bits after the point of √(nm) >= 1.
    rootOf r = fromInteger (floorRoot (numerator r * denominator r * 4^bits)) / fromInteger (denominator r * 2^bits)
    bits     = 100 :: Int

-- | A number is 0 when its real and imaginary parts are.
isZero :: Radical -> Bool
isZero (Base x) = x == 0
isZero z        = value (re z) == 0 && value (im z) == 0


--------------------------------------------------------------------------------
-- Square roots
--------------------------------------------------------------------------------

-- | The root of a real number that is not negative. The root of a fraction n/m
--   of integers is √(nm)/m. Every other root is new, and its square is the
--   number it was taken of.
root :: Radical -> Radical
root x
  | isZero x                            = 0
  | Base c <- x, Just r <- asRational c = times (1 / fromInteger (denominator r)) (integerRoot (numerator r * denominator r))
  | otherwise                           = Quad x 0 1

-- | √n for an integer n > 0. Small prime factors get a root each, so √12 is
--   2√3 and √15 is √3·√5. √2 is the cyclotomic number 2cos(π/4), which
--   keeps the amplitudes of circuits cyclotomic.
integerRoot :: Integer -> Radical
integerRoot n
  | k*k == n  = fromInteger k
  | n == 2    = Base (rootOfUnity (1/4) + rootOfUnity (-1/4))
  | otherwise = case [ p | p <- [2..100], p*p <= n, n `mod` p == 0 ] of
      p : _ | n `mod` (p*p) == 0 -> fromInteger p * integerRoot (n `div` (p*p))
            | otherwise          -> integerRoot p * integerRoot (n `div` p)
      []                         -> Quad (fromInteger n) 0 1
  where k = floorRoot n

-- | The integer part of √n, by Newton's method from above.
floorRoot :: Integer -> Integer
floorRoot n = until (\k -> k*k <= n) (\k -> (k + n `div` k) `div` 2) n


--------------------------------------------------------------------------------
-- Printing
--------------------------------------------------------------------------------

-- | An expression that can be pasted back: @1/2 - 1/3*cosPi(1/8)*sqrt(3)@. A
--   number that is not real is printed by its real and imaginary parts.
instance Show Radical where
  showsPrec p z
    | isZero y  = showsTerms p (terms x)
    | otherwise = showParen (p > 6) (showsTerms 7 (terms x) . showString " :+ " . showsTerms 7 (terms y))
    where (x, y) = (re z, im z)

-- | A sum of products: each a rational number and its other factors. It is in
--   parentheses where an operator of the precedence p needs them.
showsTerms :: Int -> [(Rational, [String])] -> ShowS
showsTerms _ []       = showString "0"
showsTerms p (t : ts) = showParen (p > level) $ showString $
                          (if negative t then "-" else "") ++ term t ++ concatMap signed ts
  where
    level | negative t || not (null ts)                                          = 6 :: Int
          | (c, fs) <- t, denominator c == 1, length fs + fromEnum (c /= 1) <= 1 = 10
          | otherwise                                                            = 7
    negative (c, _)   = c < 0
    signed u          = (if negative u then " - " else " + ") ++ term u
    term (c, factors) = intercalate "*" ([ fraction (abs c) | abs c /= 1 || null factors ] ++ factors)

-- | The terms of a real number.
terms :: Radical -> [(Rational, [String])]
terms (Quad d a b) = terms a ++ [ (c, factors ++ ["sqrt(" ++ showsTerms 0 (terms d) ")"]) | (c, factors) <- terms b ]
terms (Base x)     = [ term q c | (q, c) <- cosines x ]
  where term q c | q == 0    = (c, [])
                 | q == 1/4  = (c / 2, ["sqrt(2)"])
                 | otherwise = (c, ["cosPi(" ++ fraction q ++ ")"])

fraction :: Rational -> String
fraction r = show (numerator r) ++ (if denominator r == 1 then "" else "/" ++ show (denominator r))

-- | The rational coefficients of a number, as it is printed.
rationals :: Radical -> [Rational]
rationals z = map fst (terms (re z) ++ terms (im z))

-- | The content of some coefficients that are not all 0: the largest rational
--   number c for which they are integers times c.
content :: [Rational] -> Rational
content cs = foldr (gcd . numerator) 0 cs % foldr (lcm . denominator) 1 cs
