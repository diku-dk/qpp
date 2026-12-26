-- | What operators, numbers and vectors can do, whatever they are made of.
--
--   Shared by the symbolic `QOp` and by every concrete semantics (matrices,
--   state vectors, tensor networks, stabilizers), so the same program text
--   works against any of them.
module QPP.Algebra where

import Data.Complex (Complex((:+)))
import qualified Data.Complex as C

--------------------------------------------------------------------------------
-- Operators
--------------------------------------------------------------------------------

class HasTensorProduct o where -- Allows us to write a <.> b and a ⊗ b for tensor products
  (⊗) :: o -> o -> o

  (<.>) :: o -> o -> o
  (<.>) = (⊗)

class HasDirectSum o where -- Allows us to write a <+> b and a ⊕ b for direct sums
  (⊕) :: o -> o -> o

  (<+>) :: o -> o -> o
  (<+>) = (⊕)

class HasAdjoint o where adj :: o -> o       -- adj a is the adjoint of a
class HasQubits o where n_qubits :: o -> Int -- n_qubits a is the number of qubits a acts on

{-| The Operator type class allows us to work with both the Op symbolic operators, and concrete semantics (e.g. matrices, tensor networks, stabilizers) using the same syntax. I.e., no matter which representation we're working with, we can use the same code to compose, tensor, take adjoints, etc.

The operators form a Semigroup under composition, so we inherit Haskell's standard composition operator <>. Note that a<>b = a∘b means "first apply b, then a".
-}
-- ANCHOR: operator-class
class (Semigroup o, HasTensorProduct o, HasDirectSum o, HasAdjoint o)
    => Operator o where
  -- Compose is Haskell's semigroup operator <> with synonym ∘ for math order
  -- and >: for left-to-right.
  -- Direct sum: UTF ⊕, ASCII <+>
  -- Tensor product: UTF ⊗, ASCII <.>

  -- Syntactic sugar in Unicode and ASCII
  (∘),(>:) :: o -> o -> o
  (∘)   = (<>)         -- right-to-left composition (math operator order)
  (>:) a b = b ∘ a   -- left-to-right composition
-- ANCHOR_END: operator-class

infixr 8 ⊗, <.>
infixr 7 ⊕, <+>
infixr 6 ∘, >:


--------------------------------------------------------------------------------
-- Numbers
--------------------------------------------------------------------------------

-- | A type c of complex numbers, together with its type of real numbers. The
--   adjoint of a number is its complex conjugate.
--
--   Quotients and roots are taken of real numbers only: those of Data.Complex
--   need the exponent of a floating-point number.
class (Eq c, Floating c, HasAdjoint c, Ord (Realnum c), Floating (Realnum c)) => ComplexNumber c where
  type Realnum c
  complex  :: Realnum c -> Realnum c -> c     -- complex a b = a + ib
  realPart :: c -> Realnum c
  cisPi    :: Rational -> c                   -- e^{iπq}

instance Num r => HasAdjoint (Complex r) where adj = C.conjugate

-- | Complex numbers over any real type: `Double`, big floats, computable reals.
instance RealFloat r => ComplexNumber (Complex r) where
  type Realnum (Complex r) = r
  complex  = (:+)
  realPart = C.realPart

  -- q is reduced modulo 2 as a `Rational`, before it is rounded: the product
  -- of π with a large `Double` is off by the spacing of `Double` at that size.
  cisPi q  = C.cis (pi * fromRational (q - 2 * fromInteger (truncate (q / 2))))


--------------------------------------------------------------------------------
-- Vectors
--------------------------------------------------------------------------------

{-| We define a HilbertSpace typeclass, which we will use for states.
    The tensor product is inherited from HasTensorProduct.
 -}
-- ANCHOR: hilbertspace-class
class (ComplexNumber (Scalar v), HasTensorProduct v) => HilbertSpace v where
  type Scalar v               -- Complex numbers

  (.*)  :: Scalar v -> v -> v -- Scalar-vector multiplication
  (.+)  :: v -> v -> v        -- Vector-vector addition
  (.-)  :: v -> v -> v        -- Vector-vector subtraction
  inner :: v -> v -> Scalar v -- Inner product

  norm  :: v -> Realnum (Scalar v)   -- Vector 2-norm
  norm v = sqrt (realPart (inner v v))

  normalize :: v -> v
  normalize v
    | norm v == 0 = v
    | otherwise   = complex (1 / norm v) 0 .* v
-- ANCHOR_END: hilbertspace-class

infixr 8 .*
infixr 7 .+, .-
