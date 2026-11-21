module Programs.QFTBalanced where
import QPP
import Programs.QFT (p)

-- | Quantum Fourier Transform on n qubits with MSB input and MSB output:
--   |j⟩ ↦ 1/√(2^n) Σ_k e^{2πi jk/2^n} |k⟩
--   The same operator as Programs.QFT.qft, from the same product formula,
--   split in the middle instead of after its first factor.
qft :: Nat -> QOp
qft n = Permute [n-1, n-2 .. 0] ∘ qftrev n

-- | QFT with MSB input and LSB output (reverse order):
--   |j_1 … j_n⟩ ↦ ⊗_{l=1..n} (|0⟩ + e^{2πi 0.j_l … j_n} |1⟩)/√2
--   With n = m + r, the last r factors are qftrev r on |j_{m+1} … j_n⟩. The
--   first m are qftrev m on |j_1 … j_m⟩, except that their fractions continue
--   into the last r bits; cross m r supplies those phases.
qftrev :: Nat -> QOp
qftrev 0 = One
qftrev 1 = H
qftrev n = (Id m ⊗ qftrev r) ∘ cross m r ∘ (qftrev m ⊗ Id r)
  where m = n `div` 2
        r = n - m

-- | For l = 1..m, the |1⟩ branch of qubit l gets the phase e^{2πi 0.0…0v},
--   with one zero for each of j_l … j_m; |v⟩ is the state of the last r qubits.
--   A diagonal operator, with one controlled operator for each of the m qubits:
--   |y_1 … y_m⟩|v⟩ ↦ e^{2πi (0.y_m … y_1)(0.v)} |y_1 … y_m⟩|v⟩
--   qftrev n has n-1 of these cross terms, and (n/2) log₂ n controlled
--   operators in them when n is a power of two; Programs.QFT.qftrev has n.
cross :: Nat -> Nat -> QOp
cross 0 r = Id r
cross m r = (I ⊗ cross (m-1) r) ∘ C (Id (m-1) ⊗ fraction m r)

-- | |v⟩ ↦ e^{2πi 0.0…0v} |v⟩ on r qubits, with m zeros after the point;
--   Programs.QFT.fraction n is fraction 1 (n-1).
fraction :: Nat -> Nat -> QOp
fraction m r = foldr (⊗) One [ p k | k <- [m+1 .. m+r] ]
