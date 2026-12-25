-- | The exact semantics: the state-vector semantics without rounding.
--
--   The amplitudes are the exact numbers of "QPP.Cyclo", and the rules are
--   those of "QPP.Semantics.Statevector". States can be compared with `==`,
--   and so can operators: @evalOp a == evalOp b@ decides whether two circuits
--   are the same.
--
--   One thing is new. To normalize a state is to divide it by a square root,
--   and that root need not be an exact number. Apply (I ⊗ H) ∘ C T ∘ (H ⊗ H)
--   to |00⟩, where T = C (Phase (1/4)), and measure the second qubit: if it
--   reads 0, the length of the projected state is √((6+√2)/8), which is not a
--   sum of phases. A state is therefore a vector v together with a number s,
--   and stands for v/√s. An inner product of a state with itself, or with a
--   projection of itself, has two factors 1/√s. So probabilities need s, but
--   never its root.
module QPP.Semantics.Exact
  ( StateT(..), OpT(..), ket, evalOp, apply, applyOp
  , measureProjection, measure1, evalStep, evalProg
  , module QPP.Cyclo
  ) where

import QPP.Syntax
import QPP.Cyclo
import QPP.Semantics
import QPP.Semantics.Matrix (CMat)
import QPP.Semantics.Statevector (sourceRow)
import QPP.Util (toBits', fromBits, ilog2)
import Data.Bits (testBit)
import qualified Data.Complex as Double
import Data.Vector (Vector, (!))
import qualified Data.Vector as V
import qualified Numeric.LinearAlgebra as H

-- | @StateT s v@ is the state v/√s on n qubits: v has 2^n entries, and s is a
--   positive number.
data StateT = StateT Cyclo (Vector Cyclo) deriving Show

-- | An operator is the function that applies it, together with its arity n.
data OpT = OpT { opQubits :: Int, runOp :: Vector Cyclo -> Vector Cyclo }

instance HasQubits StateT where n_qubits (StateT _ v) = ilog2 (V.length v)
instance HasQubits OpT    where n_qubits = opQubits

ket :: [Bit] -> StateT
ket bits = StateT 1 (V.generate (2 ^ length bits) (\x -> if x == fromBits bits then 1 else 0))

evalOp :: QOp -> OpT
evalOp e = OpT (op_qubits e) (applyTo e)

apply :: OpT -> StateT -> StateT
apply (OpT n f) (StateT s v)
  | V.length v == 2^n = StateT s (f v)
  | otherwise         = error $ "A " ++ show n ++ "-qubit operator cannot act on "
                             ++ show (V.length v) ++ " amplitudes"

applyOp :: QOp -> StateT -> StateT
applyOp e = apply (evalOp e)


--------------------------------------------------------------------------------
-- The rules
--------------------------------------------------------------------------------

-- | What an operator needs of the entries of a vector: that they can be added
--   and multiplied by numbers. They are numbers, or vectors themselves.
class Linear a where
  plus  :: a -> a -> a
  times :: Cyclo -> a -> a

infixl 6 `plus`
infixr 7 `times`

instance Linear Cyclo where
  plus  = (+)
  times = (*)

instance Linear a => Linear (Vector a) where
  plus    = V.zipWith plus
  times c = V.map (times c)

-- | @applyTo e ψ@ applies @e@ to a vector ψ of 2^n entries.
--
--   For u ⊗ v, ψ is read as a table with a row for each value of u's qubits.
--   v acts on every row, and u acts on the vector whose entries are the rows.
applyTo :: Linear a => QOp -> Vector a -> Vector a
applyTo e ψ = case e of
    Id _          -> ψ
    Phase θ       -> cisPi θ `times` ψ
    X             -> ψ1 <> ψ0
    Y             -> (-i) `times` ψ1 <> i `times` ψ0
    Z             -> ψ0 <> (-1) `times` ψ1
    H             -> h `times` (ψ0 `plus` ψ1) <> h `times` (ψ0 `plus` (-1) `times` ψ1)
    SX            -> (a `times` ψ0 `plus` adj a `times` ψ1) <> (adj a `times` ψ0 `plus` a `times` ψ1)
      where a      = (1 + i) / 2
    Permute ks    -> V.generate (V.length ψ) (\x -> ψ ! sourceRow ks x)
    R u θ         -> cosine `times` ψ `plus` (-i * sine) `times` applyTo u ψ
      where w      = cisPi (θ/2)
            cosine = (w + adj w) / 2
            sine   = (w - adj w) / (2*i)
    C u           -> ψ0 <> applyTo u ψ1
    DirectSum u v -> applyTo u ψ0 <> applyTo v ψ1
    Compose u v   -> applyTo u (applyTo v ψ)
    Adjoint u     -> applyTo (dagger u) ψ
    Tensor u v    -> V.concat (V.toList (applyTo u (V.map (applyTo v) (rows (2 ^ op_qubits v)))))
  where
    (ψ0, ψ1) = V.splitAt (V.length ψ `div` 2) ψ
    rows d   = V.generate (V.length ψ `div` d) (\r -> V.slice (r*d) d ψ)

-- | The numbers in the matrices of Y and H.
i, h :: Cyclo
i = cisPi (1/2)
h = sqrt (1/2)


--------------------------------------------------------------------------------
-- States as vectors
--------------------------------------------------------------------------------

instance HasTensorProduct StateT where
  StateT s u ⊗ StateT t v = StateT (s * t) (V.concatMap (`times` v) u)

-- | Only `.+` and `inner` of two states with different s and t take a root.
--   It is an error if that root is not one of a rational number.
instance HilbertSpace StateT where
  type Scalar StateT = Cyclo
  c .* StateT s v = StateT s (c `times` v)
  StateT s u .+ StateT t v
    | s == t      = StateT s (u `plus` v)
    | otherwise   = StateT 1 ((1 / sqrt s) `times` u `plus` (1 / sqrt t) `times` v)
  ψ .- φ          = ψ .+ (-1) .* φ
  inner (StateT s u) (StateT t v) = dot u v / (if s == t then s else sqrt (s * t))
  norm ψ          = sqrt (fromRational (weight ψ))
  normalize ψ@(StateT _ v)
    | s == 0      = ψ
    | otherwise   = StateT s v
    where s = dot v v

-- | The inner product of two vectors.
dot :: Vector Cyclo -> Vector Cyclo -> Cyclo
dot u v = V.sum (V.zipWith (\a b -> adj a * b) u v)

-- | ⟨ψ|ψ⟩, rounded. It can be too small for a `RealT`.
weight :: StateT -> Rational
weight (StateT s v) = realValue (dot v v) / realValue s

-- | Two states are equal when ⟨ψ|ψ⟩ = ⟨φ|φ⟩ = ⟨ψ|φ⟩, since |ψ − φ|² is then 0.
--   The last of the three has the factor 1/√(st), so it is compared by its
--   square and its sign.
instance Eq StateT where
  StateT s u == StateT t v =
       V.length u == V.length v
    && dot u u * t == dot v v * s
    && dot u v * dot u v == dot u u * dot v v
    && realValue (dot u v) >= 0

-- | The columns of an operator's matrix.
columns :: OpT -> [Vector Cyclo]
columns (OpT n f) = [ f v | x <- [0 .. 2^n - 1 :: Int], let StateT _ v = ket (toBits' n x) ]

instance Eq OpT where
  u == v = opQubits u == opQubits v && columns u == columns v


--------------------------------------------------------------------------------
-- Measurement and programs
--------------------------------------------------------------------------------

-- | The projection onto "qubit k reads c".
measureProjection :: Int -> Int -> Bit -> OpT
measureProjection n k c = OpT n (V.imap (\x a -> if Bit (testBit x (n-1-k)) == c then a else 0))

measure1 :: (StateT, Outcomes, RNG) -> Nat -> (StateT, Outcomes, RNG)
measure1 (_, _, []) _ = error "Random numbers exhausted."
measure1 (ψ, outcomes, r:rng) k = (normalize (if outcome == 0 then ψ0 else ψ1), outcome : outcomes, rng)
  where
    ψ0      = apply (measureProjection (n_qubits ψ) k 0) ψ
    ψ1      = apply (measureProjection (n_qubits ψ) k 1) ψ
    prob0   = fromRational (weight ψ0 / weight ψ)
    outcome = Bit (r >= prob0)

evalStep :: (StateT, Outcomes, RNG) -> Step -> (StateT, Outcomes, RNG)
evalStep = evalStepWith applyOp measure1

evalProg :: Program -> StateT -> RNG -> (StateT, Outcomes, RNG)
evalProg = evalProgWith applyOp measure1


--------------------------------------------------------------------------------
-- Conversions
--------------------------------------------------------------------------------

-- | Rounded amplitudes one way, and the exact values of the `RealT`s the other.
instance Convertible StateT CMat where
  to (StateT s v) = H.asColumn (rounded s v)
  from m          = StateT 1 (V.fromList [ a :+ b | a Double.:+ b <- H.toList (H.flatten m) ])

instance Convertible StateT SparseMat where
  to ψ   = to (to ψ :: CMat)
  from _ = error "Convertible StateT SparseMat: from is not implemented"

instance Convertible OpT CMat where
  to u   = H.fromColumns (map (rounded 1) (columns u))
  from _ = error "Convertible OpT CMat: from is not implemented; build OpT via evalOp"

-- | The entries of v/√s. An entry x/√s is computed as ±√(x²/s), because x and s
--   can be too small for a `RealT` when their quotient is not.
rounded :: Cyclo -> Vector Cyclo -> H.Vector (Double.Complex RealT)
rounded s v = H.fromList [ part a Double.:+ part (-i * a) | a <- V.toList v ]
  where
    part a = fromRational (signum x) * sqrt (fromRational (x * x / realValue s))
      where x = realValue a
