-- | States with exact numbers, which leave the division by their length undone.
--
--   To normalize a vector v is to divide it by √s, where s = ⟨v|v⟩. With exact
--   numbers this is the one expensive step of a program: the cyclotomic number
--   1/s can have as many terms as the common denominator of the angles, which is
--   about 2^55 for an angle that was a `Double`. A state is therefore a vector v
--   together with the number s, and stands for v/√s.
--
--   Operators act on v alone, and a measurement compares two numbers that both
--   have the factor 1/s. So programs never divide by s. Only inner products do.
module QPP.Semantics.ExactState (ExactState(..), onVector, measureExact) where

import QPP.Algebra (complex, realPart)
import QPP.Semantics
import QPP.Syntax

-- | @ExactState s v@ is the state v/√s, with s > 0. The fields are strict, so that
--   an operator on the wrong number of qubits is an error where it is applied.
data ExactState v = ExactState !(Realnum (Scalar v)) !v

-- | Apply a linear map to a state.
onVector :: (v -> v) -> ExactState v -> ExactState v
onVector f (ExactState s v) = ExactState s (f v)

-- | `measureWith` for these states: measure v, and normalize what is left.
measureExact :: (Semantics o, HasQubits v, HilbertSpace v)
             => (o -> v -> v) -> (ExactState v, Outcomes, RNG) -> Nat -> (ExactState v, Outcomes, RNG)
measureExact applyTo (ExactState s v, outcomes, rng) k = (normalize (ExactState s v'), outcomes', rng')
  where (v', outcomes', rng') = projectWith applyTo (v, outcomes, rng) k

-- | Two states with the same s. If they have different ones, s and t, we use
--   that u/√s = √t·u/√(st) and v/√t = √s·v/√(st).
common :: HilbertSpace v => ExactState v -> ExactState v -> (Realnum (Scalar v), v, v)
common (ExactState s u) (ExactState t v)
  | s == t    = (s, u, v)
  | otherwise = (s * t, complex (sqrt t) 0 .* u, complex (sqrt s) 0 .* v)

instance HasQubits v => HasQubits (ExactState v) where
  n_qubits (ExactState _ v) = n_qubits v

instance HilbertSpace v => HasTensorProduct (ExactState v) where
  ExactState s u ⊗ ExactState t v = ExactState (s * t) (u ⊗ v)

instance HilbertSpace v => HilbertSpace (ExactState v) where
  type Scalar (ExactState v) = Scalar v
  c .* ψ    = onVector (c .*) ψ
  ψ .+ φ    = ExactState s (u .+ v)      where (s, u, v) = common ψ φ
  ψ .- φ    = ExactState s (u .- v)      where (s, u, v) = common ψ φ
  inner ψ φ = inner u v / complex s 0    where (s, u, v) = common ψ φ
  normalize ψ@(ExactState _ v)
    | s == 0    = ψ
    | otherwise = ExactState s v
    where s = realPart (inner v v)

instance (HilbertSpace v, Eq v) => Eq (ExactState v) where
  ψ == φ = u == v where (_, u, v) = common ψ φ
