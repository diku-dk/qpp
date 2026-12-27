-- | The matrix semantics: an operator on n qubits is its 2^n × 2^n matrix, and
--   a state is a column of 2^n amplitudes.
--
--   The matrices are those of hmatrix. "QPP.Semantics.Matrix.Exact" is the same
--   semantics with exact numbers.
module QPP.Semantics.Matrix
  ( StateT, OpT, ket, evalOp, apply, applyOp
  , measureProjection, measure1, evalStep, evalProg
  , CMat, CVec, RMat, SparseMat(..), sparseMat
  , module QPP.Numbers.Floating
  ) where

import Numeric.LinearAlgebra ((><), (?), kronecker, atIndex)
import qualified Numeric.LinearAlgebra as H
import QPP.Algebra (complex)
import QPP.Numbers.Floating
import QPP.Semantics
import QPP.Semantics.Matrix.Generic (IsMatrix(..), Rows(..))
import QPP.Syntax
import QPP.Util (fromBits, ilog2)

type CMat = H.Matrix ComplexT
type CVec = H.Vector ComplexT
type RMat = H.Matrix RealT


--------------------------------------------------------------------------------
-- Operators and states as matrices
--------------------------------------------------------------------------------

-- Composition is the matrix product: ∘ is `<>`, which hmatrix defines.

-- | The tensor product of a and b is their Kronecker product, with the entries
--   c_{i·p+k, j·q+l} = a_{ij}·b_{kl} if b is a p×q matrix.
instance HasTensorProduct CMat where (⊗) = kronecker

-- | The direct sum has the two matrices as blocks on the diagonal.
instance HasDirectSum CMat where a ⊕ b = H.diagBlock [a, b]
instance HasAdjoint CMat   where adj = H.tr     -- hmatrix's name for the conjugate transpose
instance HasQubits CMat    where n_qubits = ilog2 . H.rows
instance Operator CMat

instance HilbertSpace CMat where
  type Scalar CMat = ComplexT
  (.*) = H.scale
  (.+) = (+)
  (.-) = (-)
  inner a b
    | H.size a == H.size b = H.sumElements (H.conj a * b)
    | otherwise            = error $ "inner: incompatible shapes " ++ show (H.size a) ++ " != " ++ show (H.size b)
  norm = H.norm_2 . H.flatten
  normalize v
    | norm v == 0 = v
    | otherwise   = v / H.scalar (complex (norm v) 0)     -- rounds once, and not twice as v · 1/‖v‖

instance Semantics CMat where
  identity n     = H.ident (2^n)
  gate           = (2><2)
  permutation ks = H.ident (2 ^ length ks) ? sourceRows ks

instance IsMatrix CMat where
  basis bits = H.assoc (2 ^ length bits, 1) 0 [((fromBits bits, 0), 1)]

instance Rows CMat where
  rows       = H.rows
  inRows d m = H.reshape (H.rows m * H.cols m `div` d) (H.flatten m)
  transpose  = H.tr'
  halves m   = (H.takeRows h m, H.dropRows h m) where h = H.rows m `div` 2
  above a b  = H.reshape (H.cols a) (H.vjoin [H.flatten a, H.flatten b])
  select is  = (? is)


--------------------------------------------------------------------------------
-- The names of a backend
--------------------------------------------------------------------------------

type StateT = CMat
type OpT    = CMat

ket :: [Bit] -> StateT
ket = basis

-- | The rules, one for each constructor of `QOp`, are those of `eval` in
--   "QPP.Semantics". They use the operations above.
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


--------------------------------------------------------------------------------
-- Lists of the entries that are not zero
--------------------------------------------------------------------------------

-- | TODO: 1) SparseMat t, 2) Useful functions for SparseMat
data SparseMat = SparseMat ((Integer,Integer), [((Integer,Integer), ComplexT)])
   deriving (Show,Eq)

-- | The entries of a row or a column that are not zero, with their indices.
sparseMat :: CMat -> SparseMat
sparseMat mat
  | (m, n) == (1, 1) = SparseMat ((1, 1), [])
  | m == 1 || n == 1 = SparseMat (index (m, n), nonzero)
  | otherwise        = error "Use sparseOp for operators"
  where
    (m, n)       = H.size mat
    index (i, j) = (fromIntegral i, fromIntegral j)
    nonzero      = [ (index (i, j), z) | i <- [0 .. m-1], j <- [0 .. n-1]
                                       , let z = mat `atIndex` (i, j), magnitude z > tol ]

instance Convertible CMat SparseMat where
  to     = sparseMat
  from _ = error "CMat from SparseMat: not implemented yet."

-- | With this instance, @to (evalOp e) :: CMat@ is the matrix of e in every
--   backend.
instance Convertible CMat CMat where
  to   = id
  from = id
