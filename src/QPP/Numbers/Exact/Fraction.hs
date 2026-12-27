-- | Fractions u/d with a positive real denominator d.
--
--   The quotient of two cyclotomic numbers is again one, but it can be far
--   longer than they are: with w = e^{iπ/D} for a power of two D,
--
--   >  1/(1 + w) = (1 − w + w² − … − w^{D−1}) / 2
--
--   has D terms, and D is about 2^55 for an angle that was a `Double`. So a
--   quotient is kept as a fraction, as a rational number is a fraction of two
--   integers. Unlike that one, it is not in lowest terms: the numbers of
--   "QPP.Numbers.Exact.Radical" have no greatest common divisor to cancel.
--
--   The numerator u is a number, or a whole matrix. All entries of a matrix
--   then have the one denominator d. A gate changes u only, and to normalize a
--   state is to replace d by √⟨u|u⟩.
module QPP.Numbers.Exact.Fraction
  ( Fraction(..), Module(..), common, linear, bilinear, jointly ) where

import QPP.Algebra (HasAdjoint(..), HasQubits(..))
import QPP.Numbers.Exact.Cyclo (asRational, rational)
import QPP.Numbers.Exact.Radical

-- | The fraction u/d, with d > 0. Only the type of the numerator varies: the
--   denominator is always a number, also when u is a matrix. The fields are
--   strict, so that an operator on the wrong number of qubits is an error where
--   it is applied.
data Fraction u = !u :/ !Radical

infixl 7 :/

-- | A numerator can be multiplied by a number.
class Module u where
  scale :: Radical -> u -> u

  -- | u/d for d > 0, simplified where that costs little: a rational d is
  --   divided into u.
  over :: u -> Radical -> Fraction u
  over u d
    | d == 1                              = u :/ 1
    | Base c <- d, Just r <- asRational c = scale (Base (rational (1 / r))) u :/ 1
    | otherwise                           = u :/ d

-- | A number is simplified further, because one multiplication is cheap:
--
--   * If u = r·d for a rational r, then u/d = r. So s/s is 1.
--   * If d² is a rational s, then u/d = u·d/s. So 1/√2 is √2/2, and the gates
--     have the denominator 1. This is tried for a d of at most 8 terms.
instance Module Radical where
  scale = (*)
  over u d
    | u == 0                                                = 0 :/ 1
    | d == 1                                                = u :/ 1
    | times (1 / r) u == d                                  = Base (rational r) :/ 1
    | count d <= 8, Base c <- d * d, Just s <- asRational c = times (1 / s) (u * d) :/ 1
    | otherwise                                             = u :/ d
    where r = leading u / leading d

-- | u/d and v/e over one denominator: they are e·u/(d·e) and d·v/(d·e). If d
--   and e are written the same, nothing is multiplied.
common :: Module u => Fraction u -> Fraction u -> (u, u, Radical)
common (u :/ d) (v :/ e)
  | d == e    = (u, v, d)
  | otherwise = (scale e u, scale d v, d * e)


--------------------------------------------------------------------------------
-- Operations on fractions
--------------------------------------------------------------------------------

-- An operation on numerators becomes one on fractions by one of three rules.
-- Which one applies is seen from what the operation does when its arguments are
-- multiplied by a number c > 0.

-- | f (c·u) = c · f u: the denominator stays. So it is for the adjoint, the
--   transpose and the rows of a matrix.
linear :: (u -> v) -> Fraction u -> Fraction v
linear f (u :/ d) = f u :/ d

-- | f (c·u) v = f u (c·v) = c · f u v: the denominators are multiplied. So it is
--   for every product.
bilinear :: Module w => (u -> v -> w) -> Fraction u -> Fraction v -> Fraction w
bilinear f (u :/ d) (v :/ e) = f u v `over` (d * e)

-- | f (c·u) (c·v) = c · f u v: the two fractions get a common denominator
--   first. So it is for a sum, and for a matrix put together from two.
jointly :: (Module u, Module w) => (u -> u -> w) -> Fraction u -> Fraction u -> Fraction w
jointly f a b = f u v `over` d where (u, v, d) = common a b

instance HasAdjoint u => HasAdjoint (Fraction u) where adj = linear adj

instance HasQubits u => HasQubits (Fraction u) where n_qubits (u :/ _) = n_qubits u
