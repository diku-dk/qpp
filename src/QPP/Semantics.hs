-- | What operators and programs mean, for every backend and any numbers.
--
--   `eval` gives the meaning of an operator, `measureWith` that of a
--   measurement, and `evalProgWith` that of a program. They are written once,
--   for any type of operators in the class `Semantics`. The modules below this
--   one say what these operators are, and how to compose, tensor and add them:
--   "QPP.Semantics.Matrix" has matrices, and "QPP.Semantics.Statevector" has
--   functions on states.
--
--   == The backend module convention
--
--   A backend is the module that a program imports. It ends with the names that
--   all backends have, for its own types of states and operators, so that
--   programs need no type annotations. @QPP.Semantics.Matrix@ and
--   @.Statevector@ have floating-point numbers. @.Matrix.Exact@ and
--   @.Statevector.Exact@ are the same with exact numbers, whose matrices have
--   one denominator for all their entries ("QPP.Numbers.Exact.Fraction"). @.MPS@
--   has its own rules for operators, because they work on the sites of single
--   qubits and truncate. @.Stabilizer@ is an exercise hole still to be filled.
--
--   Every backend defines the same names:
--
--   [@StateT@]   the backend's state representation.
--   [@OpT@]      the backend's operator representation (which may be a
--                function/closure rather than an evaluated object, as long as
--                @apply@ can consume it).
--   [@ket@]      @:: [Int] -> StateT@ — build a computational-basis state.
--   [@evalOp@]   @:: QOp -> OpT@ — evaluate a symbolic operator.
--   [@apply@]    @:: OpT -> StateT -> StateT@.
--   [@applyOp@]  @:: QOp -> StateT -> StateT@ — @applyOp e = apply (evalOp e)@.
--                A state on another number of qubits than @e@ is an error.
--   [@measure1@] @:: (StateT, Outcomes, RNG) -> Nat -> (StateT, Outcomes, RNG)@.
--   [@evalStep@] @:: (StateT, Outcomes, RNG) -> Step -> (StateT, Outcomes, RNG)@.
--   [@evalProg@] @:: Program -> StateT -> RNG -> (StateT, Outcomes, RNG)@.
--
--   A user picks a backend by importing exactly one @QPP.Semantics.*@ module;
--   swapping that single import line switches the whole program to another
--   backend. This is why the "QPP" umbrella re-exports syntax, rewriting and
--   pretty-printing but never a backend — the choice has to be explicit.
--
--   A backend also brings its own numbers. It re-exports the module that
--   defines them, and swapping the backend swaps these names too:
--
--   [@ComplexT@]  the amplitudes, with @+ - * /@, literals, @sqrt@ and the
--                 complex conjugate @adj@. It is the `Scalar` of @StateT@.
--   [@RealT@]     lengths and probabilities, with @+ - * /@, literals, @sqrt@
--                 and @<@. It is the `Realnum` of @StateT@.
--   [@cisPi@]     @:: Rational -> ComplexT@ — the phase e^{iπq}.
--   [@cosPi@]     @:: Rational -> RealT@ — its real part, cos(πq).
--   [@:+@]        @:: RealT -> RealT -> ComplexT@ — a number by its real and
--                 imaginary part, as an expression or as a pattern.
--   [@realPart@, @imagPart@, @magnitude@] @:: ComplexT -> RealT@.
--   [@toDouble@]  @:: RealT -> Double@ — for printing, and for functions such
--                 as @acos@ that not every backend has.
--
--   The numbers of @.Matrix@, @.Statevector@ and @.MPS@ are the rounded ones of
--   "QPP.Numbers.Floating", where `RealT` is `Double`. Those of the @.Exact@
--   backends are the exact ones of "QPP.Numbers.Exact", where only @toDouble@
--   rounds. A program that writes `RealT` for its lengths and probabilities
--   runs on every backend.
--
--   Backends also give their @OpT@ an instance of `Convertible` to the
--   floating-point @CMat@, which is how the test suites compare them against
--   the dense reference "QPP.Semantics.Matrix".
module QPP.Semantics where

import QPP.Algebra
import QPP.PrettyPrint.Op (showOp)
import QPP.Syntax
import Data.Array(accumArray,elems)
import Data.Bits (bit, (.&.))
import Data.List (foldl')


--------------------------------------------------------------------------------
-- The meaning of an operator
--------------------------------------------------------------------------------

-- | The operators of a semantics. They can be composed, tensored and summed,
--   as `Operator` and `HilbertSpace` say. What is left is where to begin.
class (Operator o, HasQubits o, HilbertSpace o) => Semantics o where
  identity    :: Nat -> o            -- on n qubits
  gate        :: [Scalar o] -> o     -- a one-qubit gate: its 2×2 matrix, row by row
  permutation :: [Nat] -> o          -- see `Permute`

-- | An expression means the same in every semantics: each constructor of `QOp`
--   is the operation of that name on the operators of the semantics.
eval :: Semantics o => QOp -> o
eval e = case e of
    Id n          -> identity n
    Phase q       -> cisPi q .* identity 0
    X             -> gate [0, 1,
                           1, 0]
    Y             -> gate [0, -i,
                           i,  0]
    Z             -> gate [1,  0,
                           0, -1]
    H             -> gate [h,  h,
                           h, -h]
    SX            -> gate [0.5 * (1 + i), 0.5 * (1 - i),
                           0.5 * (1 - i), 0.5 * (1 + i)]
    -- A rotation axis a is Hermitian and unitary, so a ∘ a = I and
    -- exp(-ix·a) = cos x·I − i·sin x·a. With w = e^{ix}, the coefficients are
    -- cos x = (w + adj w)/2 and i·sin x = (w − adj w)/2.
    R a q         -> (0.5 * (w + adj w)) .* identity (op_qubits a)
                  .- (0.5 * (w - adj w)) .* eval a      where w = cisPi (q / 2)
    Permute ks    -> permutation ks
    C a           -> identity (op_qubits a) ⊕ eval a
    Tensor a b    -> eval a ⊗ eval b
    DirectSum a b -> sameQubits a b (eval a ⊕ eval b)
    Compose a b   -> sameQubits a b (eval a ∘ eval b)
    Adjoint a     -> eval (dagger a)
  where
    i = complex 0 1
    h = complex (1 / sqrt 2) 0
    sameQubits a b result
      | op_qubits a == op_qubits b = result
      | otherwise = error $ "Dim-mismatch between " ++ showOp a ++ " and " ++ showOp b

-- | @Permute ks@ sends |b₀…bₙ₋₁⟩ to |b_{k₀}…b_{kₙ₋₁}⟩. Row x of its matrix is
--   therefore row @sourceRows ks !! x@ of the identity: the one that has qubit
--   kⱼ set exactly when x has qubit j set.
sourceRows :: [Nat] -> [Int]
sourceRows ks = [ sum [ qubit k | (j, k) <- zip [0..] ks, x .&. qubit j /= 0 ] | x <- [0 .. 2^n - 1] ]
  where n       = length ks
        qubit j = bit (n - 1 - j) :: Int     -- qubit j of a row index


--------------------------------------------------------------------------------
-- Measurement
--------------------------------------------------------------------------------

-- | The projection of n qubits onto "qubit k reads b".
projection :: Semantics o => Nat -> Nat -> Bit -> o
projection n k b = identity k ⊗ gate (if b == 0 then [1,0,0,0] else [0,0,0,1]) ⊗ identity (n - k - 1)

-- | Measure qubit k of a state, given how operators are applied to states: project
--   the state onto the outcome, and normalize it.
measureWith :: (Semantics o, HasQubits s, HilbertSpace s)
            => (o -> s -> s) -> (s, Outcomes, RNG) -> Nat -> (s, Outcomes, RNG)
measureWith applyTo before k = (normalize ψ, outcomes, rng)
  where (ψ, outcomes, rng) = projectWith applyTo before k

-- | Draw the outcome of a measurement, and project the state onto it. The
--   outcome is 0 if the sample r is below ⟨ψ|ψ₀⟩ / ⟨ψ|ψ⟩, so ψ may have any
--   length but 0.
projectWith :: (Semantics o, HasQubits s, HilbertSpace s)
            => (o -> s -> s) -> (s, Outcomes, RNG) -> Nat -> (s, Outcomes, RNG)
projectWith _ (_, _, []) _ = error "Random numbers exhausted."
projectWith applyTo (ψ, outcomes, r:rng) k
  | weight == 0 = error "The zero vector cannot be measured."
  | otherwise   = (if outcome == 0 then ψ0 else ψ1, outcome : outcomes, rng)
  where
    ψ0        = applyTo (projection (n_qubits ψ) k 0) ψ
    ψ1        = applyTo (projection (n_qubits ψ) k 1) ψ
    overlap φ = realPart (inner ψ φ)
    weight    = overlap ψ
    outcome   = Bit (realToFrac r * weight >= overlap ψ0)


--------------------------------------------------------------------------------
-- Numerical tolerance
--------------------------------------------------------------------------------

-- | The tolerance for rounding errors: `QPP.Semantics.Matrix.sparseMat` drops
--   entries whose magnitude is at most `tol`. The MPS backend's per-state
--   `EvalCfg` carries its own `tol` field, defaulting to the same value.
tol :: Fractional r => r
tol = 1e-12


--------------------------------------------------------------------------------
-- Conversions between representations
--------------------------------------------------------------------------------

-- | Conversion between two representations of the same object, e.g. a
--   backend's `StateT` and a dense matrix or a sparse amplitude list. Used to
--   compare backends against each other and to print states uniformly.
class Convertible a b where
  to   :: a -> b
  from :: b -> a


--------------------------------------------------------------------------------
-- The shared Step/Program interpreter
--------------------------------------------------------------------------------

-- | Shared `Step` interpreter, generalized over a monoidal annotation `w`
--   (e.g. the MPS backend's truncation `Profile`; `w ~ ()` for backends with
--   nothing to report). Backends supply unitary application (including any
--   arity checking they want) and single-qubit measurement; `Measure` and
--   `Initialize` handling is identical across backends and lives here.
--   `Initialize` measures the qubits and applies X-corrections where the
--   outcome differs from the requested classical value.
evalStepWithW :: (Monoid w, HasQubits st)
              => (QOp -> st -> (st, w))                                    -- ^ apply a unitary
              -> ((st, Outcomes, RNG) -> Nat -> ((st, Outcomes, RNG), w))  -- ^ measure one qubit
              -> (st, Outcomes, RNG) -> Step -> ((st, Outcomes, RNG), w)
evalStepWithW applyU meas (st, outs, rng) step = case step of
  Unitary op -> let (st', w) = applyU op st in ((st', outs, rng), w)

  -- outcomes are latest-first, so ks is reversed on input
  Measure ks ->
    foldl' (\(acc, w) k -> let (acc', w') = meas acc k in (acc', w <> w'))
           ((st, outs, rng), mempty) (reverse ks)

  Initialize ks vs ->
    let n = n_qubits st
        ((st', os, rng'), w1) = evalStepWithW applyU meas (st, [], rng) (Measure ks)
        -- Outcome + value (modulo 2) for each initialized qubit: 1 where they differ
        corrections     = zipWith (+) os vs
        -- Now we build the full list, including unaffected qubits
        corrFull        = accumArray (+) 0 (0,n-1) (zip ks corrections)
        corrOp          = foldl (⊗) One [ if c == 1 then X else Id 1 | c <- elems corrFull ]
        (res, w2)       = evalStepWithW applyU meas (st', outs, rng') (Unitary corrOp)
    in (res, w1 <> w2)

-- | Shared program evaluator: fold `evalStepWithW` over the steps.
evalProgWithW :: (Monoid w, HasQubits st)
              => (QOp -> st -> (st, w))
              -> ((st, Outcomes, RNG) -> Nat -> ((st, Outcomes, RNG), w))
              -> Program -> st -> RNG -> ((st, Outcomes, RNG), w)
evalProgWithW applyU meas prog st rng =
  foldl' (\(acc, w) s -> let (acc', w') = evalStepWithW applyU meas acc s in (acc', w <> w'))
         ((st, [], rng), mempty) prog

-- | Annotation-free instantiations (w ~ ()).
evalStepWith :: HasQubits st
             => (QOp -> st -> st)                                    -- ^ apply a unitary
             -> ((st, Outcomes, RNG) -> Nat -> (st, Outcomes, RNG))  -- ^ measure one qubit
             -> (st, Outcomes, RNG) -> Step -> (st, Outcomes, RNG)
evalStepWith applyU meas acc step =
  fst $ evalStepWithW (\op st -> (applyU op st, ()))
                      (\a k -> (meas a k, ()))
                      acc step

evalProgWith :: HasQubits st
             => (QOp -> st -> st)
             -> ((st, Outcomes, RNG) -> Nat -> (st, Outcomes, RNG))
             -> Program -> st -> RNG -> (st, Outcomes, RNG)
evalProgWith applyU meas prog st rng =
  fst $ evalProgWithW (\op s -> (applyU op s, ()))
                      (\a k -> (meas a k, ()))
                      prog st rng
