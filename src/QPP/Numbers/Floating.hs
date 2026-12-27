-- | The numbers of the floating-point backends.
--
--   A backend brings its own numbers. The matrix, state-vector and MPS
--   semantics re-export this module, and the exact semantics re-export
--   "QPP.Numbers.Exact", which defines the same names for exact numbers.
module QPP.Numbers.Floating
  ( ComplexT, RealT, Complex((:+)), realPart, imagPart, magnitude
  , cisPi, cosPi, toDouble
  ) where

import Data.Complex (Complex(..), realPart, imagPart, magnitude)
import qualified QPP.Algebra as Algebra

type RealT    = Double
type ComplexT = Complex RealT

-- | The phase e^{iπq}.
cisPi :: Rational -> ComplexT
cisPi = Algebra.cisPi

-- | The real part of `cisPi`, cos(πq).
cosPi :: Rational -> RealT
cosPi = realPart . cisPi

-- | The number as a `Double`. The exact numbers are rounded here.
toDouble :: RealT -> Double
toDouble = id
