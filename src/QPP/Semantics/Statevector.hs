-- | The state-vector semantics: a state is a column of 2^n amplitudes, and an
--   operator is the function that applies it. The 2^n × 2^n matrix of an
--   operator is never built.
--
--   A state ψ has one row for each value of its qubits. The operations on
--   operators are formulas on these rows:
--
--   >  u ∘ v     apply v, then u
--   >  u ⊕ v     u on the upper half of the rows, v on the lower half
--   >  u ⊗ v     ψ as a table with a row for each value of u's qubits and a
--   >            column for each value of v's: v on every row, u on every column
--
--   ψ may hold several states side by side, one in each column, and every
--   operator treats them alike. The tensor product uses this: it hands all rows
--   of its table to v at once, as the columns of one matrix.
module QPP.Semantics.Statevector
  ( StateT, OpT, ket, evalOp, apply, applyOp
  , measureProjection, measure1, evalStep, evalProg
  , Action(..), act
  , module QPP.Numbers.Floating
  ) where

import QPP.Numbers.Floating
import QPP.Semantics
import QPP.Semantics.Matrix (CMat)
import QPP.Semantics.Matrix.Generic (IsMatrix(..), Rows(..))
import QPP.Syntax


--------------------------------------------------------------------------------
-- Operators as functions
--------------------------------------------------------------------------------

-- | An operator on n qubits, as the function that applies it to every column
--   of a matrix with 2^n rows.
data Action m = Action { opQubits :: Int, runOp :: m -> m }

-- | Apply an operator to a state, or to several states side by side.
act :: IsMatrix m => Action m -> m -> m
act (Action n f) ψ
  | rows ψ == 2^n = f ψ
  | otherwise     = error $ "A " ++ show n ++ "-qubit operator cannot act on "
                         ++ show (rows ψ) ++ " amplitudes"

-- | Applied to the identity, an operator returns its matrix.
matrix :: IsMatrix m => Action m -> m
matrix (Action n f) = f (identity n)

instance HasQubits (Action m) where n_qubits = opQubits

instance Semigroup (Action m) where
  Action n f <> Action m g = Action (same n m) (f . g)

instance IsMatrix m => HasDirectSum (Action m) where
  Action n f ⊕ Action m g = Action (same n m + 1) $ \ψ ->
    let (ψ0, ψ1) = halves ψ in f ψ0 `above` g ψ1

instance IsMatrix m => HasTensorProduct (Action m) where
  Action n f ⊗ Action m g = Action (n + m) (onColumns . onRows)
    where onColumns = as (2^n) f
          onRows    = as (2^n) (transpose . as (2^m) g . transpose)
          as d h ψ  = inRows (rows ψ) (h (inRows d ψ))     -- h on the entries of ψ in d rows

instance IsMatrix m => HasAdjoint (Action m) where
  adj u = Action (opQubits u) (adj (matrix u) ∘)

instance IsMatrix m => Operator (Action m)

-- | The inner product of two operators is that of their matrices.
instance IsMatrix m => HilbertSpace (Action m) where
  type Scalar (Action m) = Scalar m
  c .* Action n f          = Action n ((c .*) . f)
  Action n f .+ Action m g = Action (same n m) (\ψ -> f ψ .+ g ψ)
  Action n f .- Action m g = Action (same n m) (\ψ -> f ψ .- g ψ)
  inner u v                = inner (matrix u) (matrix v)

-- | The gate is written out entry by entry and not as a matrix product. Each
--   product is then rounded on its own, so that amplitudes which cancel do so
--   exactly.
instance IsMatrix m => Semantics (Action m) where
  identity n        = Action n id
  permutation ks    = Action (length ks) (select (sourceRows ks))
  gate [a, b, c, d] = Action 1 $ \ψ ->
    let (ψ0, ψ1) = halves ψ in (a .* ψ0 .+ b .* ψ1) `above` (c .* ψ0 .+ d .* ψ1)
  gate _            = error "A one-qubit gate has four entries"

-- | The number of qubits of two operators that are composed or summed.
same :: Int -> Int -> Int
same n m
  | n == m    = n
  | otherwise = error $ "Operators on " ++ show n ++ " and " ++ show m
                     ++ " qubits cannot be composed or summed"

-- | Operators are equal if their matrices are.
instance (IsMatrix m, Eq m) => Eq (Action m) where
  u == v = opQubits u == opQubits v && matrix u == matrix v

instance (IsMatrix m, Convertible m CMat) => Convertible (Action m) CMat where
  to     = to . matrix
  from m = Action (n_qubits m) (from m ∘)


--------------------------------------------------------------------------------
-- The names of a backend
--------------------------------------------------------------------------------

type StateT = CMat
type OpT    = Action CMat

ket :: [Bit] -> StateT
ket = basis

-- | The rules, one for each constructor of `QOp`, are those of `eval` in
--   "QPP.Semantics". They use the operations above.
evalOp :: QOp -> OpT
evalOp = eval

apply :: OpT -> StateT -> StateT
apply = act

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
