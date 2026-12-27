-- | The MPS semantics: what an operator /does to a matrix product state/.
--
--   The state-vector semantics ("QPP.Semantics.Statevector") applies an
--   operator to the 2^n amplitudes of a state. This backend applies it to a
--   matrix product state ("QPP.Semantics.MPS.State"): a chain of n sites,
--   whose size is set by its bond dimensions and not by n.
--
--   `applyAt k e ψ` applies @e@ to the qubits k, k+1, … of ψ. The rules are
--   those of the state-vector semantics, on another representation of ψ:
--
--   >  u ∘ v     apply v, then u
--   >  u ⊗ v     apply u to its qubits, then v to the qubits after them
--   >  C u       ψ₀ + (u applied to ψ₁)
--   >  u ⊕ v     (u applied to ψ₀) + (v applied to ψ₁)
--   >  R u θ     cos(πθ/2) ψ − i sin(πθ/2) (u applied to ψ)
--
--   ψ₀ and ψ₁ are ψ with the first qubit projected onto 0 and onto 1
--   (`project`), and u and v then act on the qubits after it. In the
--   state-vector semantics ψ₀ and ψ₁ are the two halves of the rows of ψ, and
--   one result is placed above the other. Here they are states on all the
--   qubits, and the two results are added. A one-qubit gate is its 2×2
--   matrix from the matrix semantics, applied to the site of its qubit, and
--   so is a rotation about X, Y or Z. `Phase` multiplies the state by a
--   number, and `Permute` changes the order of the qubits and no site.
--
--   The sum is the only rule that changes a bond dimension. Its two terms
--   were computed from ψ and differ from it only at the sites of the qubits
--   in the operator's support (`op_support`), so they are added and
--   compressed from the first of those sites to the last (`sumOn`), and the
--   bond dimensions stored after a sum are again the Schmidt ranks of the
--   state.
--
--   The names of the backend convention ("QPP.Semantics") are built on this
--   recursion. @evalOp e@ is the function @applyAt 0 e@ together with the
--   arity of @e@, `apply` runs it on a state of that many qubits, and
--   @applyOp e@ is @apply (evalOp e)@.
--
--   The MPS data type and its operations are in "QPP.Semantics.MPS.State", and
--   the diagonal-core specialization in "QPP.Semantics.MPS.Diagonal". What
--   programs need of both is re-exported here, so importing this module is
--   enough to use the backend.
--
--   A run has statistics, its `Profile`: `applyProfiled`, `evalProgProfiled`
--   and `measure1Profiled` return it, and `apply`, `evalProg` and `measure1`
--   do not. The work is the same.
--
--   TODO: 1. Implement "physical" permutation of MPS sites
--         2. Optimized multi-qubit rotation and multi-controlled gates
module QPP.Semantics.MPS
  ( Site(..), MPS(..), StateT, OpT(..)
  , Trunc(..), EvalCfg(..), defaultCfg
  , Profile(..)
  , ket, toSparseMat, mpsToDenseVec, opToDenseMat
  , measureProjection, measure1, measure1Profiled, sampleAll
    -- Diagonal-core MPS
  , DiagSite(..), DiagMPS(..)
  , mkDiagMPS, dNSites, siteToDiag
  , isDiagonalSite, isDiagonalMPS
  , toDiagMPS, fromDiagMPS
  , sampleDiagMPS, measureDiagMPS
  , sampleAllDiag, measureAllDiag
  , apply, applyOp, applyProfiled, evalStep, evalProg, evalProgProfiled
  , evalOp, applyAt
  , dagger
  , approxCfg, moveCenterToPhys, bondDimensions, maxBondDimension
    -- Diagrams of sites and stored states, from "QPP.PrettyPrint.MPS"
  , DiagramRow(..), showTikZRows, showTikZSites, showTikZMPS, showTikZAutomaton
    -- The numbers of the amplitudes
  , module QPP.Numbers.Floating
  ) where

import qualified Data.Set as S
import QPP.Syntax
import QPP.Numbers.Floating
import QPP.Util
import QPP.Semantics hiding (gate)
import QPP.Semantics.Matrix (CMat)
import QPP.Semantics.MPS.State
import QPP.Semantics.MPS.Diagonal
import QPP.PrettyPrint.MPS (DiagramRow(..), showTikZRows, showTikZSites, showTikZMPS, showTikZAutomaton)
import qualified Numeric.LinearAlgebra as H

type StateT = MPS

-- | An operator is the function that applies it, together with its arity n.
--   `apply` runs the function on a state of n qubits.
data OpT = OpT { opQubits :: !Int, runOp :: MPS -> MPS }

instance HasQubits OpT where n_qubits = opQubits

evalOp :: QOp -> OpT
evalOp e = OpT (op_qubits e) (applyAt 0 e)

-- | Apply an operator to a state on the same number of qubits.
apply :: OpT -> StateT -> StateT
apply op = fst . applyProfiled op

-- | @applyOp e ψ@ applies the operator @e@ to the state ψ.
applyOp :: QOp -> StateT -> StateT
applyOp e = apply (evalOp e)

-- | `apply` with the profile of the run. A state on another number of qubits
--   than the operator is an error.
applyProfiled :: OpT -> StateT -> (StateT, Profile)
applyProfiled (OpT n f) ψ
  | n_qubits ψ == n = profiled f ψ
  | otherwise       = error $ "A " ++ show n ++ "-qubit operator cannot act on a "
                           ++ show (n_qubits ψ) ++ "-qubit state"

-- | @applyAt k e ψ@ applies @e@ to the qubits k, k+1, … of ψ.
applyAt :: Int -> QOp -> MPS -> MPS
applyAt k e ψ = case e of
    Id _          -> ψ
    Phase θ       -> scale (cisPi θ) ψ
    Permute ks    -> permute k ks ψ
    R u θ | u `notElem` [X, Y, Z]
          -> scale (cosine :+ 0) ψ `plus` scale (0 :+ (-sine)) (applyAt k u ψ)
      where cosine :+ sine = cisPi (θ / 2)
    C u           -> ψ0 `plus` applyAt (k+1) u ψ1
    DirectSum u v -> applyAt (k+1) u ψ0 `plus` applyAt (k+1) v ψ1
    Compose u v   -> applyAt k u (applyAt k v ψ)
    Adjoint u     -> applyAt k (dagger u) ψ
    Tensor u v    -> applyAt (k + op_qubits u) v (applyAt k u ψ)
    _             -> gate (eval e) k ψ  -- X, Y, Z, H, SX, R about X, Y or Z
  where
    ψ0   = project 0 k ψ
    ψ1   = project 1 k ψ
    plus = sumOn ψ [ k + q | q <- S.toList (op_support e) ]

-- | The projection onto "qubit k reads c", as an operator. Unlike `measure1`
--   it does not normalize the state.
measureProjection :: Int -> Int -> Bit -> OpT
measureProjection n k c = OpT n (project c k)

-- | The matrix of an operator: its columns are the dense vectors of the
--   operator applied to each basis state, prepared with the given
--   configuration, so the matrix shows what the operator does under that
--   configuration's truncation. Intended for small n.
opToDenseMat :: EvalCfg -> OpT -> CMat
opToDenseMat cfg' op =
  let n          = opQubits op
      mkKet bits = (ket bits) { cfg = cfg' }
      columns    = [ mpsToDenseVec (apply op (mkKet (toBits' n j))) | j <- [0 .. pow2 n - 1] ]
  in H.fromBlocks [columns]

instance Convertible OpT CMat where
  to     = opToDenseMat defaultCfg
  from _ = error "Convertible OpT CMat: from is not implemented; build OpT via evalOp"

-- Steps / programs: shared interpreter from QPP.Semantics.
evalStep :: (StateT, Outcomes, RNG) -> Step -> (StateT, Outcomes, RNG)
evalStep = evalStepWith (apply . evalOp) measure1

evalProg :: Program -> StateT -> RNG -> (StateT, Outcomes, RNG)
evalProg = evalProgWith (apply . evalOp) measure1

-- | `evalProg` with the profile of the run: of its unitaries and of the
--   moves of the centre in its measurements.
evalProgProfiled :: Program -> StateT -> RNG -> ((StateT, Outcomes, RNG), Profile)
evalProgProfiled = evalProgWithW (applyProfiled . evalOp) measure1Profiled
