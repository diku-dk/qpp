-- | The matrix semantics with exact numbers.
module QPP.Semantics.Matrix.Exact
  ( StateT, OpT, ket, evalOp, apply, applyOp
  , measureProjection, measure1, evalStep, evalProg
  , CMat, module QPP.Complex.Exact
  ) where

import qualified Data.Complex as Double
import qualified Data.Vector as V
import qualified Numeric.LinearAlgebra as H
import QPP.Complex.Exact
import QPP.Semantics
import qualified QPP.Semantics.Matrix as Double (CMat, SparseMat)
import QPP.Semantics.Matrix.Generic
import QPP.Syntax

type CMat = Matrix ComplexT

-- | Rounded entries one way, and the exact values of the `Double`s the other.
instance Convertible CMat Double.CMat where
  to (Matrix m n v) = (m H.>< n) [ toDouble a Double.:+ toDouble b | a :+ b <- V.toList v ]
  from m            = Matrix (H.rows m) (H.cols m)
    (V.fromList [ realToFrac a :+ realToFrac b | a Double.:+ b <- H.toList (H.flatten m) ])

instance Convertible CMat Double.SparseMat where
  to m   = to (to m :: Double.CMat)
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
measure1 = measureWith apply

evalStep :: (StateT, Outcomes, RNG) -> Step -> (StateT, Outcomes, RNG)
evalStep = evalStepWith applyOp measure1

evalProg :: Program -> StateT -> RNG -> (StateT, Outcomes, RNG)
evalProg = evalProgWith applyOp measure1
