-- | The matrix semantics with exact numbers. A state is a column of a matrix, and
--   its length is kept beside it: see "QPP.Semantics.ExactState".
module QPP.Semantics.Matrix.Exact
  ( StateT, OpT, ket, evalOp, apply, applyOp
  , measureProjection, measure1, evalStep, evalProg
  , CMat, ExactState(..), module QPP.Complex.Exact
  ) where

import qualified Data.Complex as Double
import qualified Data.Vector as V
import qualified Numeric.LinearAlgebra as H
import QPP.Complex.Exact
import QPP.Semantics
import QPP.Semantics.ExactState
import qualified QPP.Semantics.Matrix as Double (CMat, SparseMat)
import QPP.Semantics.Matrix.Generic
import QPP.Syntax

type CMat = Matrix ComplexT

-- | Rounded entries one way, and the exact values of the `Double`s the other.
instance Convertible CMat Double.CMat where
  to (Matrix m n v) = (m H.>< n) [ toDouble a Double.:+ toDouble b | a :+ b <- V.toList v ]
  from m            = Matrix (H.rows m) (H.cols m)
    (V.fromList [ realToFrac a :+ realToFrac b | a Double.:+ b <- H.toList (H.flatten m) ])

-- | v is multiplied by 1/√s before its entries become `Double`s, because v and
--   √s can both be too small for one. The factor is a rational number that is
--   much closer to 1/√s than a `Double` can be.
instance Convertible (ExactState CMat) Double.CMat where
  to (ExactState s v) = to (fromRational (1 / realValue (sqrt s)) .* v)
  from                = ExactState 1 . from

instance Convertible (ExactState CMat) Double.SparseMat where
  to ψ   = to (to ψ :: Double.CMat)
  from _ = error "ExactState from SparseMat: not implemented yet."

instance Show (ExactState CMat) where
  show (ExactState s v)
    | s == 1    = show v
    | otherwise = show v ++ "\ndivided by sqrt(" ++ show s ++ ")"


--------------------------------------------------------------------------------
-- The names of a backend
--------------------------------------------------------------------------------

type StateT = ExactState CMat
type OpT    = CMat

ket :: [Bit] -> StateT
ket = ExactState 1 . basis

evalOp :: QOp -> OpT
evalOp = eval

apply :: OpT -> StateT -> StateT
apply = onVector . (∘)

applyOp :: QOp -> StateT -> StateT
applyOp = apply . evalOp

measureProjection :: Nat -> Nat -> Bit -> OpT
measureProjection = projection

measure1 :: (StateT, Outcomes, RNG) -> Nat -> (StateT, Outcomes, RNG)
measure1 = measureExact (∘)

evalStep :: (StateT, Outcomes, RNG) -> Step -> (StateT, Outcomes, RNG)
evalStep = evalStepWith applyOp measure1

evalProg :: Program -> StateT -> RNG -> (StateT, Outcomes, RNG)
evalProg = evalProgWith applyOp measure1
