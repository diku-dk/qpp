-- | The exact semantics: the state-vector semantics without rounding.
--
--   The amplitudes are the exact numbers of "QPP.Complex.Exact", and the rules
--   are those of "QPP.Semantics.Statevector". States can be compared with
--   `==`, and so can operators: @evalOp a == evalOp b@ decides whether two
--   circuits are the same.
--
--   One thing is new. To normalize a state is to divide it by a square root,
--   and arithmetic with roots is slow. Apply (I ⊗ H) ∘ C T ∘ (H ⊗ H) to |00⟩,
--   where T = C (Phase (1/4)), and measure the second qubit: if it reads 0,
--   the length of the projected state is √((6+√2)/8). We leave that division
--   undone. A state is a vector v together with a number s, and stands for
--   v/√s. Gates act on v alone. An inner product of a state with itself, or
--   with a projection of itself, has two factors 1/√s, so probabilities need s
--   but never its root.
module QPP.Semantics.Exact
  ( StateT(..), OpT(..), ket, evalOp, apply, applyOp
  , measureProjection, measure1, evalStep, evalProg
  , module QPP.Complex.Exact
  ) where

import QPP.Syntax
import QPP.Complex.Exact
import QPP.Semantics
import QPP.Semantics.Matrix (CMat)
import QPP.Semantics.Statevector (sourceRow)
import QPP.Util (toBits', fromBits, ilog2)
import Data.Bits (testBit)
import qualified Data.Complex as Double
import Data.Vector (Vector, (!))
import qualified Data.Vector as V
import qualified Numeric.LinearAlgebra as H

-- | @StateT s v@ is the state v/√s on n qubits: v has 2^n entries, and s is
--   positive.
data StateT = StateT RealT (Vector ComplexT) deriving Show

-- | An operator is the function that applies it, together with its arity n.
data OpT = OpT { opQubits :: Int, runOp :: Vector ComplexT -> Vector ComplexT }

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
  times :: ComplexT -> a -> a

infixl 6 `plus`
infixr 7 `times`

instance Linear ComplexT where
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
i, h :: ComplexT
i = cisPi (1/2)
h = sqrt (1/2)


--------------------------------------------------------------------------------
-- States as vectors
--------------------------------------------------------------------------------

instance HasTensorProduct StateT where
  StateT s u ⊗ StateT t v = StateT (s * t) (V.concatMap (`times` v) u)

instance HilbertSpace StateT where
  type Scalar  StateT = ComplexT
  type Realnum StateT = RealT
  c .* StateT s v = StateT s (c `times` v)
  ψ .+ φ          = StateT s (u `plus` v) where (s, u, v) = common ψ φ
  ψ .- φ          = ψ .+ (-1) .* φ
  inner ψ φ       = dot u v / (s :+ 0)    where (s, u, v) = common ψ φ
  norm ψ          = sqrt (realPart (inner ψ ψ))
  normalize ψ@(StateT _ v)
    | s == 0      = ψ
    | otherwise   = StateT s v
    where s = weight ψ

instance Eq StateT where
  ψ == φ = u == v where (_, u, v) = common ψ φ

-- | Two states with the same s. If they have different ones, s and t, we use
--   that u/√s = √t·u/√(st) and v/√t = √s·v/√(st). This takes two roots.
common :: StateT -> StateT -> (RealT, Vector ComplexT, Vector ComplexT)
common (StateT s u) (StateT t v)
  | s == t    = (s, u, v)
  | otherwise = (s * t, (sqrt t :+ 0) `times` u, (sqrt s :+ 0) `times` v)

-- | The inner product of two vectors.
dot :: Vector ComplexT -> Vector ComplexT -> ComplexT
dot u v = V.sum (V.zipWith (\a b -> adj a * b) u v)

-- | ⟨v|v⟩ of the state v/√s.
weight :: StateT -> RealT
weight (StateT _ v) = realPart (dot v v)

-- | The columns of an operator's matrix.
columns :: OpT -> [Vector ComplexT]
columns (OpT n f) = [ f v | x <- [0 .. 2^n - 1 :: Int], let StateT _ v = ket (toBits' n x) ]

instance Eq OpT where
  u == v = opQubits u == opQubits v && columns u == columns v


--------------------------------------------------------------------------------
-- Measurement and programs
--------------------------------------------------------------------------------

-- | The projection onto "qubit k reads c".
measureProjection :: Int -> Int -> Bit -> OpT
measureProjection n k c = OpT n (V.imap (\x a -> if Bit (testBit x (n-1-k)) == c then a else 0))

-- | The outcome is 0 if r is below the probability of 0, which is the quotient
--   of the weights of ψ0 and ψ. We compare r with it without dividing.
measure1 :: (StateT, Outcomes, RNG) -> Nat -> (StateT, Outcomes, RNG)
measure1 (_, _, []) _ = error "Random numbers exhausted."
measure1 (ψ, outcomes, r:rng) k
  | weight ψ == 0 = error "The zero vector cannot be measured."
  | otherwise     = (normalize (if outcome == 0 then ψ0 else ψ1), outcome : outcomes, rng)
  where
    ψ0      = apply (measureProjection (n_qubits ψ) k 0) ψ
    ψ1      = apply (measureProjection (n_qubits ψ) k 1) ψ
    outcome = Bit (realToFrac r * weight ψ >= weight ψ0)

evalStep :: (StateT, Outcomes, RNG) -> Step -> (StateT, Outcomes, RNG)
evalStep = evalStepWith applyOp measure1

evalProg :: Program -> StateT -> RNG -> (StateT, Outcomes, RNG)
evalProg = evalProgWith applyOp measure1


--------------------------------------------------------------------------------
-- Conversions
--------------------------------------------------------------------------------

-- | Rounded amplitudes one way, and the exact values of the `Double`s the other.
instance Convertible StateT CMat where
  to (StateT s v) = H.asColumn (rounded s v)
  from m          = StateT 1 (V.fromList [ realToFrac a :+ realToFrac b | a Double.:+ b <- H.toList (H.flatten m) ])

instance Convertible StateT SparseMat where
  to ψ   = to (to ψ :: CMat)
  from _ = error "Convertible StateT SparseMat: from is not implemented"

instance Convertible OpT CMat where
  to u   = H.fromColumns (map (rounded 1) (columns u))
  from _ = error "Convertible OpT CMat: from is not implemented; build OpT via evalOp"

-- | The entries of v/√s. Only their quotient is rounded to a `Double`, because
--   an entry and √s can both be too small for one.
rounded :: RealT -> Vector ComplexT -> H.Vector (Double.Complex Double)
rounded s v = H.fromList [ quotient a Double.:+ quotient b | a :+ b <- V.toList v ]
  where
    quotient x = fromRational (realValue x / scale)
    scale      = realValue (sqrt s)
