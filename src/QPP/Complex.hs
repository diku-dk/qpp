-- | The numbers of the floating-point backends.
--
--   A backend brings its own numbers. The matrix, state-vector and MPS
--   semantics re-export this module, and the exact semantics re-exports
--   "QPP.Complex.Exact", which defines the same names for exact numbers.
module QPP.Complex
  ( ComplexT, RealT, Complex((:+)), realPart, imagPart, magnitude
  , cisPi, cosPi, toDouble
  ) where

import Data.Complex (Complex(..), realPart, imagPart, magnitude, conjugate, cis)
import QPP.Syntax (HasAdjoint(..))

type RealT    = Double
type ComplexT = Complex RealT

-- | The adjoint of a number is its complex conjugate.
instance HasAdjoint ComplexT where adj = conjugate

-- | The phase e^{iπq}. Every backend converts its angles here, so that they
--   agree to the last bit: `Phase q` is the scalar @cisPi q@, and `R a q` has
--   the cosine and the sine of @cisPi (q/2)@.
cisPi :: Rational -> ComplexT
cisPi q = cis (piRadians q)

-- | The real part of `cisPi`, cos(πq).
cosPi :: Rational -> RealT
cosPi = realPart . cisPi

-- | The number as a `Double`. The exact numbers are rounded here.
toDouble :: RealT -> Double
toDouble = id

-- | The angle πq in radians.
--
--   q is reduced modulo 2 as a `Rational` before the conversion. The product
--   of π with a large `Double` is rounded to the spacing of `Double` at that
--   size, so the unreduced angle of `Phase 87654321` is off by about 1e-8.
--   The remainder has the sign of q: a q in (−2, 2) is converted as it
--   stands.
piRadians :: Rational -> RealT
piRadians q = pi * fromRational (q - 2 * fromInteger (truncate (q / 2)))
