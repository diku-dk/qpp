-- | The state-vector semantics with exact numbers. How operators act on a state
--   is defined in "QPP.Semantics.Statevector", for any numbers. A state keeps
--   its length beside its vector: see "QPP.Semantics.ExactState".
module QPP.Semantics.Statevector.Exact
  ( StateT, OpT, ket, evalOp, apply, applyOp
  , measureProjection, measure1, evalStep, evalProg
  , Action(..), ExactState(..), module QPP.Complex.Exact
  ) where

import QPP.Complex.Exact
import QPP.Semantics
import QPP.Semantics.ExactState
import QPP.Semantics.Matrix.Exact (CMat)
import QPP.Semantics.Matrix.Generic (basis)
import QPP.Semantics.Statevector (Action(..), act)
import QPP.Syntax

type StateT = ExactState CMat
type OpT    = Action CMat

ket :: [Bit] -> StateT
ket = ExactState 1 . basis

evalOp :: QOp -> OpT
evalOp = eval

apply :: OpT -> StateT -> StateT
apply = onVector . act

applyOp :: QOp -> StateT -> StateT
applyOp = apply . evalOp

measureProjection :: Nat -> Nat -> Bit -> OpT
measureProjection = projection

measure1 :: (StateT, Outcomes, RNG) -> Nat -> (StateT, Outcomes, RNG)
measure1 = measureExact act

evalStep :: (StateT, Outcomes, RNG) -> Step -> (StateT, Outcomes, RNG)
evalStep = evalStepWith applyOp measure1

evalProg :: Program -> StateT -> RNG -> (StateT, Outcomes, RNG)
evalProg = evalProgWith applyOp measure1
