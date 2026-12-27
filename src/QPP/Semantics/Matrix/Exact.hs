-- | The matrix semantics with exact numbers.
--
--   A matrix is a fraction u/d: a matrix u of cyclotomic numbers with square
--   roots, and one denominator d > 0 for all its entries. A state is a column
--   of such a matrix. The gates have the denominator 1, so a circuit computes
--   with u alone, and to normalize a state is to replace d by √⟨u|u⟩. Nothing
--   is divided: see "QPP.Numbers.Exact.Fraction".
module QPP.Semantics.Matrix.Exact
  ( StateT, OpT, ket, evalOp, apply, applyOp
  , measureProjection, measure1, evalStep, evalProg
  , CMat, module QPP.Numbers.Exact
  ) where

import qualified Data.Complex as Double
import qualified Data.Vector as V
import qualified Numeric.LinearAlgebra as H
import QPP.Numbers.Exact
import QPP.Numbers.Exact.Fraction
import QPP.Numbers.Exact.Radical
import QPP.Semantics
import qualified QPP.Semantics.Matrix as Double (CMat, SparseMat)
import QPP.Semantics.Matrix.Generic
import QPP.Syntax

-- | A matrix of numbers over one number: the denominator is not a matrix.
type CMat = Fraction (Matrix Radical)

instance Module (Matrix Radical) where
  scale c = mapEntries (c *)

-- The operations of a matrix u/d are those of u, by the three rules for
-- fractions: products multiply the denominators, sums take a common one, and
-- everything else leaves it alone.

instance Semigroup CMat        where (<>) = bilinear (<>)
instance HasTensorProduct CMat where (⊗)  = bilinear (⊗)
instance HasDirectSum CMat     where (⊕)  = jointly (⊕)
instance Operator CMat

instance HilbertSpace CMat where
  type Scalar CMat = ComplexT
  (.*)  = bilinear scale
  (.+)  = jointly (entrywise (+))
  (.-)  = jointly (entrywise (-))
  inner = bilinear dot

  -- ‖u/d‖ = √⟨u|u⟩ / d, and the normalized u/d is u / √⟨u|u⟩: neither takes
  -- the root of a fraction, and the second does not use d at all.
  norm (u :/ d) = realPart (root (dot u u) `over` d)
  normalize ψ@(u :/ _)
    | isZero s  = ψ
    | otherwise = u `over` root s
    where s = dot u u

instance Semantics CMat where
  identity n     = unit n :/ 1
  permutation ks = select (sourceRows ks) (identity (length ks))
  gate           = inRows 2 . foldr1 above . map entry
    where entry (z :/ d) = Matrix 1 1 (V.singleton z) :/ d

instance Rows CMat where
  rows (u :/ _)   = rows u
  inRows k        = linear (inRows k)
  transpose       = linear transpose
  select is       = linear (select is)
  above           = jointly above
  halves (u :/ d) = (top :/ d, bottom :/ d) where (top, bottom) = halves u

instance IsMatrix CMat where
  basis bits = column bits :/ 1

-- | u/d = v/e when e·u − d·v is 0.
instance Eq CMat where
  a == b = V.all isZero (entries (entrywise (-) u v)) where (u, v, _) = common a b

-- | The matrix u, and the denominator below it if it is not 1. It is printed as
--   d or as √(d²), whichever is shorter: @divided by sqrt(30)@.
instance Show CMat where
  show (u :/ d)
    | d == 1    = show u
    | otherwise = show u ++ "\ndivided by " ++ (if length square < length plain then square else plain)
    where
      plain  = show d
      square = "sqrt(" ++ show (d * d) ++ ")"

-- | Rounded entries one way, and the exact values of the `Double`s the other.
--   An entry is divided by d as a rational number before it becomes a `Double`,
--   because both can be too small for one.
instance Convertible CMat Double.CMat where
  to (Matrix m n v :/ d) = (m H.>< n) [ rounded (re x) Double.:+ rounded (im x) | x <- V.toList v ]
    where rounded x = fromRational (value x * factor)
          factor    = 1 / value d
  from m = Matrix (H.rows m) (H.cols m) (V.fromList (map exact (H.toList (H.flatten m)))) :/ 1
    where exact z = u       -- a number that was a `Double` has the denominator 1
            where u :/ _ = realToFrac (Double.realPart z) :+ realToFrac (Double.imagPart z)

instance Convertible CMat Double.SparseMat where
  to ψ   = to (to ψ :: Double.CMat)
  from _ = error "CMat from SparseMat: not implemented yet."


--------------------------------------------------------------------------------
-- The names of a backend
--------------------------------------------------------------------------------

type StateT = CMat
type OpT    = CMat

ket :: [Bit] -> StateT
ket = basis

evalOp :: QOp -> OpT
evalOp = eval

apply :: OpT -> StateT -> StateT
apply = (∘)

applyOp :: QOp -> StateT -> StateT
applyOp = apply . evalOp

measureProjection :: Nat -> Nat -> Bit -> OpT
measureProjection = projection

measure1 :: (StateT, Outcomes, RNG) -> Nat -> (StateT, Outcomes, RNG)
measure1 = measureWith (∘)

evalStep :: (StateT, Outcomes, RNG) -> Step -> (StateT, Outcomes, RNG)
evalStep = evalStepWith applyOp measure1

evalProg :: Program -> StateT -> RNG -> (StateT, Outcomes, RNG)
evalProg = evalProgWith applyOp measure1
