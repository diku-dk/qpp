# test/

Validation test suites for QPP. Built with `tasty` + `tasty-hunit` +
`tasty-quickcheck`. Shared deps live in the `test-common` cabal stanza; each
suite is a `test-suite` stanza in `qpp.cabal`.

Run everything with `cabal test all`. Run one suite with `cabal test AlgebraTest`,
or with tasty options via `cabal run AlgebraTest -- -p '/pushComposes/'`.

Backends are abbreviated MS (`QPP.Semantics.Matrix`, the dense reference),
MPS (`QPP.Semantics.MPS`), SV (`QPP.Semantics.Statevector`), MSX
(`QPP.Semantics.Matrix.Exact`) and SVX (`QPP.Semantics.Statevector.Exact`),
matching the qualified import aliases used in the test files.

## Test suites

| Suite | What it covers |
|---|---|
| `BackendValidation` | Cross-backend matrix equivalence (MS ↔ MPS ↔ SV ↔ MSX ↔ SVX), unitarity, adjoint involution, rotation algebra, permutation inverse. `applyOp` in every backend: it is `apply (evalOp e)`, gives the same state in all five, and rejects a state of another size. The matrices for any numbers (`QPP.Semantics.Matrix.Generic`), with `Double` entries: operators and programs agree with MS. Has caught six MPS/SV bugs to date. |
| `ExactTest` | The exact numbers (`QPP.Numbers.Exact` and the modules under it) and the exact semantics, compared with `==` and no tolerance. Numbers: the laws of `+`, `*`, `/` and `adj` on random cyclotomic numbers, their values against the floating-point ones, the sums of the n-th roots of unity, real and imaginary parts, printing, and the errors (division by zero, the real root of a negative number, an unsupported function, more than 4096 terms, within five seconds). Square roots: random expressions with nested roots against their floating-point values and in algebraic identities, their order, one number written in two ways, roots of complex numbers, rounding of differences that nearly cancel. Circuits: `u ∘ adj u` is the identity, MSX and SVX give equal operators, `qft n` is the Fourier matrix for n up to 5, unitaries keep the length. States: `normalize` and `norm` are exact for projected states, also with a root in a root, and states of different lengths are added, compared and multiplied. Programs against SV, and MSX against SVX, on a shared supply of samples, 1200 measurements, whose probability 2⁻¹²⁰⁰ is below the smallest `Double`, and a run of unlikely outcomes. Four measurements in a circuit whose angles were converted from `Double`s give the outcomes and the state of SV, two such states can be added, and an amplitude of one is exactly 1. Fractions: quotients of numbers with such angles are exact, and a state with 8 unrelated quotients as amplitudes exceeds the limit. A state is printed as its numerators and their denominator. A matrix has one denominator: a circuit has the denominator 1 and leaves that of a measured state as it is written, also through 32 controlled Hadamards; a program with measurements keeps the numerators cyclotomic; states with one denominator are added without multiplying it; a gate and a direct sum are built from fractions with different denominators. |
| `StatevectorTest` | The state-vector semantics on its own. Agreement with MS for every arity from 0 to 8 qubits: random expressions, several states side by side (`applyOp e ψ = M(e) ψ`), and every constructor in fixed positions. Each rule of the semantics as it is written, on the halves of a state and on the rows and columns of its table, with no operator matrix. Linearity, norm, adjoints, sizes, several states at once. Programs against MS on a shared supply of samples, `measure1` against the amplitudes, `Initialize`. The worked examples of the lecture notes. |
| `BitTest` | The classical bit `Bit` (`QPP.Bit`): `+` and `*` modulo 2, printing as 0 and 1, the conversions from `Bool` and `Int` and to `Int`, the error for a number that is not a bit (including `ket [0,2]`), and the sum of a list of bits as its parity. |
| `MPSTest` | MPS-internal invariants the cross-backend suites can't see: canonical-center validity (isometry check per site) after random ops/measurements, *binding* truncation (`approxCfg` with maxBond below the bond dimension that the state needs, which a dense SVD confirms), profiling stats, deterministic program-level oracle vs MS on a shared RNG, `R` with `Phase`/`Adjoint`-carrying axes, the arity check of `apply`, `applyOp`, `applyProfiled` and the unitary steps of a program. Canonical compression of sums: fixed cases (the Fourier transform of a basis state is stored as a product state and loses nothing under maxBond 1; W and GHZ states before and after the Fourier transform), and over `RandomQOp` and pairs of ops the stored bond dimensions are the Schmidt ranks of the dense state at the bonds of the stored chain, and under a cap the distance from the exact state is at most the profile's `normError`. |
| `MatrixPrepTest` | Pure helpers in `Programs.MatrixPreparation` (`toBitString`, `splitList`, `padToPowerOf2`); `buildRowQOp` row preparation; `matrixPrep` block encoding correctness and unitarity; three-backend agreement on prepared circuits. |
| `SamplingTest` | `sampleAll` / `measure1` / diagonal-MPS sampling: determinism, index mapping, Born-rule agreement, cross-method and cross-backend histograms, truncation safety. |
| `AlgebraTest` | Simplifier preservation, adjoint distribution, and operator-algebra laws, each checked under all three backends; the angle reduction of `cleanOnes`; the gate identities of `fuseOps` (adjoint pairs, `SX ∘ SX = X` in both spellings, same-axis rotations, permutations), with a soundness property under all three backends; also checks that the shared shrinkers terminate. |
| `TypeCheckTest` | QOp widths, malformed subterms, permutations, exact Pauli-fragment decisions, and conservative adjoint-phase proofs; checks phases and accepted rotation axes against dense matrix semantics, including anticommutation and conjugation. |
| `UOpTest` | General unitary syntax, arbitrary and zero dimensions, list construction, permutation adjoints with unequal block sizes, pretty printing, and symbolic QOp lowering/normalization through `qft 16`. Normalization checks dimensions, idempotence, and phase-preserving vector action. Raw and normalized lowering are also compared with QOp matrices, including rotation signs, half angles, period four, and scalar phases. The normalization tests are in the helper module `UOpNormalizationTests.hs`. |
| `TikZTest` | Syntax-tree structure and operand order, exact angles, protected Forest labels, empty and singleton lists, symbolic dimensions, optional qubit counts, and separation of syntax from styling. `make -C latex` additionally compiles the tree gallery. |
| `MPSDiagramTest` | TikZ diagrams of matrix product states (`QPP.PrettyPrint.MPS`). Pinned drawings: a list of sites as a tensor diagram (nodes, bonds with their dimensions, legs with their bits, no line for a bond of dimension 1, open bonds at the ends of a piece of a chain); a stored state (left isometries, center, right isometries, the logical qubit on each leg after a `Permute`, the scalar); the unrolled automaton (a state per bond index, an arrow per nonzero entry, entries other than 1, two bits between one pair of states, names, start and accepting state); stacked rows and cuts. The labels of numbers (`texNumber`): fractions, square roots, phases, decimals, rounding noise. Sites that do not fit are an error. Over `RandomQOp` applied to a basis state: a node per site with one center and isometries on its two sides, the drawn bonds are `bondDimensions` above 1, the legs are `phys2log`, the automaton has a state per bond index and an arrow per nonzero entry. `make -C latex` additionally compiles the gallery page. |
| `TreeTest` | Text drawings of syntax trees (`QPP.PrettyPrint.Tree`). Pinned drawings: operand order, qubit counts beside the labels, a rotation with its axis as its child, the notes' two-qubit Fourier transform, list constructors with one, three and no operands, sizes that are not powers of two, dimensions beyond machine integers. Labels: leaves as `showOp` spells them, exact angles, the width rules. Over `RandomQOp`, a drawing read back from its text is the constructor tree, which the suite writes out independently of the printer, for QOp and for UOp as lowered and as normalized, with and without sizes; a drawing has a row of labels per level, nothing outside the tree and no trailing spaces; and the Forest printer gives the same nodes at the same depths. |
| `QFTTest` | QFT-specific identities and three-backend agreement on `qft n`. |
| `QCircTest` | Flat circuits (`QPP.QCirc`): fixed gate extractions (time order, wire windows, phases on no wires, `qft 3`), `toQOp` placement by identity padding and by permutation conjugation, round-trip and idempotence properties over `RandomQOp`, agreement of the circuit `Operator` instances with QOp's, and hand-built circuits on shuffled wires checked for well-formedness, unitarity, and an independent CNOT bit-rule specification. Rewrite passes (`flatten`, `compact`, `absorbPermutations`, `fuse`, `collectPhases`, `simplify`): fixed cases, matrix preservation on extracted, hand-built and permutation-heavy circuits, structural post-conditions (elementary gates, full support, no permutation but a trailing one, a single leading phase), the `qft 4` gate count, and idempotence of `simplify`. Diagonal gates: canonical trees from sums, compositions and controlled phases, idle-wire detection, the structural fallback above `maxDiagonalWires`, and fusion across spellings (`Z` with `C (Phase 1)`, a rotation with a phase gate, controlled phases in either wire order) and past other diagonal gates; wire ordering before fusion (controls, tensor factors, rotation axes, permutations on shuffled wires); composite diagonals on three and four shuffled wires (`DiagCirc`): matrix preservation by every pass, no two fused gates on one wire set, idempotence of `simplify`. Layers: ASAP layering keeps every gate and the order on each wire, layers are wire-disjoint (span layers row-disjoint), depth lies between the busiest wire and the gate count, fixed cases including `qft 3`. Diagrams: pinned text and quantikz drawings of controls across idle wires, swaps, a Toffoli with its target between its controls, phase gates, numbered boxes on non-consecutive wires, the one-box fallback, scalars and the empty circuit; shape properties (a row per wire and gap of one width; a header, a layer row and a bare-wire row per span layer in the vertical drawing; a comment per scalar, a row per wire, one quantikz cell per span layer). |
| `HurgTest` | Programs for Quantinuum's tools (`QPP.Hurg`). `toTket` keeps the operator, global phase included, and returns its ancillas to |0⟩: over `RandomQOp`, `Hard`, `Undone` and `Phases`, and for the Fourier transform. Only gates of Tket remain. A product of phases written as one operator takes no more native gates than the phases one by one. Fixed gate lists and gate counts. The text of `showHugr`, read back by a small interpreter that also checks that each qubit is used once and freed, gives the outcome probabilities of the QPP program: random programs with measurements and preparations in the middle, teleportation, the repeater, the adder. Applications of the Fourier transform and the repeater (`HurgApplications.hs`) give the answer of the theory: phase estimation, the order of 7 modulo 15, sums and multiples of a superposition, Bell pairs over chains of links in three bases, the CHSH game, teleported states. The text of a Bell pair is pinned. A function of `showLibrary` does what its program does to the state that a random operator prepares, seen through another random operator. The declarations of `showGuppy` and `showBrat` are pinned, and names that guppy or BRAT cannot use are refused. If `python3`, or the Python that `QPP_PYTHON` names, has the package `guppylang`, guppy programs that call QPP are run (`use_guppy.py`). With the emulator and a `brat` on the `PATH` that has the option `--link`, so are BRAT programs (`use_qpp.brat`). Malformed programs are errors. If Quantinuum's emulator is installed (`cabal run InstallEmulator`), programs are also checked by Quantinuum's compiler and run in their simulator, 2000 shots each, by `emulate` (`QPP.Hurg.Emulate`), and so are larger applications, up to a repeater on 98 qubits. |

## Generators (in `Generators.hs`)

| Generator | Produces |
|---|---|
| `RandomQOp` | An `n`-qubit `QOp` with recursion depth ≤ `d` (both ∈ [1,4]). Arity-preserving shrink. |
| `genQOpAt n d` | Same, parameterised — used inside `RandomQOp`'s `arbitrary`. |
| `genQOpBase n` | A leaf op of arity `n`: primitive (X, Y, Z, H, SX, Id), `Phase q`, `Permute π`, or `R ax θ`. |
| `genPauli n` | An `n`-qubit Pauli string (tensor of `Id 1`/`X`/`Y`/`Z`). Used as `R` axis. |
| `genPermutation n` | A permutation of `[0..n-1]`, via QuickCheck's `shuffle`. |
| `genRat` | A rational in `[-7,7]/[1,8]`. |
| `Arbitrary Bit` | A bit, 0 or 1. Shrinks from 1 to 0. |
| `RandomVec`, `RandomMatrix` | Random complex vectors / square matrices (small integer entries). In `MatrixPrepTest`. |
| `RandomQCirc` | A circuit on 1–4 wires with up to four gates, each on up to two distinct shuffled wires and a depth-1 payload of matching arity. Shrinks by dropping a gate or shrinking a payload. In `QCircTest`. |
| `PermCirc` | A circuit on 2–4 wires mixing `Permute` gates on shuffled wire subsets with random one-qubit gates. Shrinks by dropping a gate. In `QCircTest`. |
| `DiagCirc` | A circuit on 2–4 wires of composite diagonal gates (`genDiagonal`: phases, `Z`, rotations about `Z`/`Id 1` tensor axes, under controls, sums, products, compositions and adjoints) on two to four shuffled wires each. Shrinks by dropping a gate. In `QCircTest`. |
| `Hard` | An operator that `RandomQOp` seldom or never makes, on up to 5 qubits: a gate, a rotation about an axis that need not be a Pauli string, a permutation or a dense diagonal under any number of controls. In `HurgTest`. |
| `Undone` | A circuit on 2–4 wires with four gates that later gates undo, most of them under a control, and random gates around and between them. Shrinks by dropping a gate. In `HurgTest`. |
| `Phases` | A diagonal operator on 3–5 wires, the product of up to eight phases, each on up to three wires that must all be 1, or have an odd number of 1s. `apart` makes a gate of each, `together` one direct sum of all. Shrinks by dropping a phase. In `HurgTest`. |
| `RandomProgram` | A program on 1–3 qubits with up to four random steps, then a random operator and a measurement of all qubits. Shrinks by dropping a step or shrinking an operator. In `HurgTest`. |
| `genExpr n d`, `genHermitian n d` | `genExpr` is `genQOpAt` with rotations about any Hermitian axis. `genHermitian` makes the axes: Pauli strings, `H`, self-inverse permutations, and their tensors, controls, direct sums and conjugates `u† h u`. `shrinkExpr` drops the `shrinkQOp` candidates whose axes are no longer Hermitian. In `StatevectorTest`. |
| `Applied` | An expression of 0–5 qubits with one to three states of those qubits side by side. Shrinks to one state, then the expression. In `StatevectorTest`. |

QC budget: `QuickCheckTests 50`, `QuickCheckMaxSize 5` (4 in MatrixPrepTest).
`StatevectorTest` sets a budget per group for the default of 100 tests and,
unlike the other suites, scales with the command line:
`cabal run StatevectorTest -- --quickcheck-tests 1000` runs ten times as many
cases.
The shrinkers are arity-preserving so the shrunk counterexample is still a
valid input for the property. Every shrink candidate must also be strictly
smaller than its input. Otherwise a failing property never finishes
shrinking and the suite looks hung. AlgebraTest's "Shrinkers terminate"
group checks this against a size measure.

## Properties asserted today

### `BackendValidation`

| Property | Idea |
|---|---|
| `MPS matches MS`, `SV matches MS`, `Exact matches MS` | Full-matrix equivalence via `to (MPS.evalOp op) :: CMat` vs `MS.evalOp op` (and likewise SV and EX). |
| `applyOp e = apply (evalOp e), the same in every backend` | On a random basis state, `applyOp` and `apply . evalOp` of each backend give the state of the Matrix backend. |
| `applyOp rejects a state of another size` | A 2-qubit operator on a 3-qubit state is an error in each backend. |
| `MPS output is unitary` | `U · U† = I` for the materialized MPS matrix. |
| `op ∘ adj op = I (MPS)` | End-to-end inverse. |
| `adj² (op) = op (MPS)` | Adjoint involution. |
| `R ax 0 = Id` | Rotation zero point. |
| `R ax 2θ = (R ax θ)²` | Angle additivity. |
| `R ax θ ∘ R ax (-θ) = I` | Rotation inverse. |
| `Permute π ∘ π⁻¹ = Id` | Permutation inverse. |

### `StatevectorTest`

`S(e)` is `SV.applyOp e` and `M(e)` is `MS.evalOp e`. For `u ⊗ v`, the table
of a state has a row for each value of the qubits of `u` and a column for
each value of the qubits of `v`.

| Group | Properties |
|---|---|
| Matrix semantics, 0 to 8 qubits | `to (SV.evalOp e) = M(e)` for random expressions of each arity 0 to 8. `S(e) ψ = M(e) ψ` for each arity 0 to 8, on one to four states side by side. Fixed expressions at each size: every gate and rotation on every qubit, `C X` on every neighbouring pair, controls on all other qubits, qubit rotations and reversal, `qft` and its adjoint, a tensor product at every split, direct sums. |
| The rules | One property per constructor, stated on the state alone: `Id`, `Phase`, a gate on the two amplitudes, `Permute` moving the amplitude at `b₀…bₙ₋₁` to `b_{k₀}…b_{kₙ₋₁}`, `R u θ = cos α ψ − i sin α S(u) ψ`, `C u` on the lower half, `u ⊗ v` as `S(v)` on every row of the table and `S(u)` on every column, `u ⊕ v` on the halves, `u ∘ v`, `Adjoint u = S(dagger u)`. |
| Algebra | `S(e)` is linear and keeps the norm; `S(Adjoint e)` undoes `S(e)`; `⟨φ, S(e) ψ⟩ = ⟨S(Adjoint e) φ, ψ⟩`; several states side by side are transformed one by one; `to (from m) = m`; `apply` and `applyOp` reject a state of another size. |
| The operator interface | On operators made from random matrices, `⊗`, `⊕`, `∘`, `adj`, `.*`, `.+`, `.-`, `inner` and `norm` give what they give on the matrices, also on three states side by side. The instances follow `applyOp`: `evalOp u ⊗ evalOp v = evalOp (u ⊗ v)`, and so for `⊕`, `∘` and `adj`. Chapter 2's line `evalOp (C X) ∘ (evalOp H ⊗ evalOp I)`; operators on different numbers of qubits are not composed. |
| Programs and measurement | `evalProg` gives the outcomes, final state and remaining samples of MS on random programs of 1 to 8 qubits. `measure1` against the amplitudes: outcome 0 exactly when the sample lies below the probability of 0, and the normalised branch. Measuring twice repeats the outcome. The two projections of a qubit are complementary and idempotent. After `Initialize ks vs`, measuring `ks` gives `vs`; `Initialize` records no outcome and uses one sample per qubit. |
| Worked examples | `H ⊗ C X` and `C X ⊗ H` on the amplitudes 1 to 8; `H ⊗ C X` on `|010⟩`; `Measure [2,0]` and `Initialize [2,0] [0,0]` on `(|000⟩ + |101⟩)/√2` with the samples 3/4, 1/4. |

### `MatrixPrepTest`

| Property | Idea |
|---|---|
| Block extraction | Upper-left `2^n × 2^n` of `evalOp (matrixPrep M)` equals `M / ‖M‖_F`. |
| Unitarity | `matrixPrep` always produces a unitary. |
| Three-backend match | MS = MPS = SV for `matrixPrep`. |
| Row prep correctness | `buildRowQOp v |0..0⟩ = v / ‖v‖`. |

### `AlgebraTest`

Most properties compare both sides under MS, MPS and SV (`eqMat`), so a
failure names the backend that disagrees. Identity-axis phase regressions
compare the rewritten term in these three backends with the original dense
semantics; this also covers zero-qubit rotations that MPS cannot evaluate
before rewriting.

| Group | Properties |
|---|---|
| Simplifier preservation | `cleanOnes`, `cleanAdjoints`, `liftComposes`, `doComposes`, `pushComposes`, and the combined `cleanop` preserve `evalOp`. Identity-axis rotations retain their phase under tensor, control, and direct sum, including after identity factors merge; `pushComposes` leaves `(a⊗b)∘(c⊗d)` alone when the tensor splits differ. |
| Shrinkers terminate | Every `shrinkRat` and `shrinkQOp` candidate is strictly smaller under a size measure and keeps the arity. |
| Adjoint distribution | `adj (a ∘ b) = adj b ∘ adj a`; `adj` distributes over `⊗`, `⊕`, `C`; `adj (R ax θ) = R ax (-θ)` for Pauli axes; `adj (Permute π) = Permute (permInvert π)`; `adj (adj a) = a`. |
| Algebraic structure | `Compose`/`Tensor` associativity; identity laws for `Id n` and `One`; bifunctoriality `(a⊗b)∘(c⊗d) = (a∘c)⊗(b∘d)`; `(a⊕b)∘(c⊕d) = (a∘c)⊕(b∘d)`; `C a = Id n_a ⊕ a`. |
| Pauli / Clifford identities | `X² = Y² = Z² = H² = I`; `(C X)² = I`; `H X H = Z`; `H Z H = X`; `(I⊗H) CX (I⊗H) = CZ`; `R Z θ ∘ X = X ∘ R Z (-θ)`. |
| Permutation algebra | `Permute [0..n-1] = Id n`; `Permute π ∘ Permute σ = Permute (σ∘π)`; conjugating `X` on qubit 0 by `Permute π` moves it to qubit `π⁻¹[0]`. |
| Rotation algebra | `R ax 4 = Id n`; `R ax (θ₁+θ₂) = R ax θ₁ ∘ R ax θ₂`; `Tr(R ax θ) = 2 cos(πθ/2)` for 1-qubit axes. |
| Phase identities | `Phase a ∘ Phase b = Phase (a+b)`; `Phase 0 = Phase 2 = Id 0`. |
| Bifunctoriality bisect | HUnit cases pinning down the minimal `C(P)∘P` trigger of a former MPS/MS disagreement. |

### `QFTTest`

| Property | Idea |
|---|---|
| `qft 1 = H`, `qft 2 = DFT_4`, `qft 3 = DFT_8` | Fixed cases against explicit matrices. |
| `qft n = analytic DFT` | `ω^{jk}/√N` entrywise. |
| `qft n |0⟩ = uniform` | Uniform superposition from the zero ket. |
| `qft n is unitary`, `qft n ∘ adj (qft n) = I` | Unitarity two ways. |
| `(qft n)⁴ = I`, `(qft n)² = index reversal` | Order-4 and the bit-reversal permutation. |
| `MS / MPS / SV agree on qft` | Three-backend agreement. |

`MPSTest` and `SamplingTest` document their own properties in their module
headers.

## Bugs caught so far

The current property suite has surfaced (and led to fixes for):

1. `permutationSwaps`'s `pos` array initialised as `p0` instead of `p0⁻¹`
   (only manifested on non-self-inverse permutations like 3-cycles).
2. `R axis θ` single-qubit case applied the bare Pauli, ignoring θ.
3. `R` multi-qubit sign error (`+i·s·P` instead of `−i·s·P`).
4. `SX` matrix `(p,p,m,p)` — non-unitary typo.
5. `dagger SX = Adjoint SX` infinite recursion.
6. `supportInterval` empty-support fallback out-of-bounds.
7. `MatrixPreparation.calculate{Real,Complex}Gate` sign convention.
8. `createRotationsDS` left-leaning DirectSum tree (dim-mismatch on
   non-power-of-2 chunk counts).
9. `op_support` for `Compose (Permute ks) b` returning ∅ when `b` had
   empty support.
10. `svd_compact` returned the *untruncated* singular values next to
    truncated U/V — any binding `maxBond` crashed on a dimension mismatch
    (the truncating branch had never been exercised).
11. Stale `center_site` bookkeeping (`addLocal` windows not covering the
    inputs' centers; `swapSites` and `tensorMPS` not maintaining the
    center) — wrong *measurement probabilities* while the state vector
    itself stayed correct, so `BackendValidation` couldn't see it.
12. `R` with a phase-carrying axis (`Phase q ⊗ P`, `q` non-integer): MPS used
    the two-term formula `c·I − i·s·φP` while MS took the matrix exponential.
    The two agree only when `φ² = 1`, that is, for a Hermitian axis. Both
    backends now use the two-term formula, the rotation identity for a
    Hermitian axis.
13. 1-qubit `R` rotations went through the LCU-plus-SVD path, breaking
    closure of the diagonal-core MPS class under 1-qubit gates
    (SamplingTest's "Closure under 1q + Permute + Phase").
14. Truncation statistics stored inside the state's `cfg` dropped one
    branch's counters at every `addLocal` merge — `C a` reported *fewer*
    SVDs than evaluating `a` alone. Fixed by moving stats to a `Profile`
    monoid emitted per-SVD and threaded through the evaluation
    (`applyProfiled` / `evalProgProfiled`).
15. `pushComposes` fused `(a⊗b)∘(c⊗d)` into `(a∘c)⊗(b∘d)` even when `a`
    and `c` act on different numbers of qubits, producing an ill-formed
    term. It showed up as a hang rather than a failure because the
    shrinkers never terminated.
16. `cleanOnes` discarded the phase of `R (Id n) q`, changing controlled
    and direct-sum operators. It now retains `Phase (-q/2) ⊗ Id n`;
    the previously disabled `cleanop` preservation property is enabled.
16. `compressRange` truncated in one sweep over the sites that `addLocal`
    had stacked. Those sites are not isometries, so each two-site SVD cut
    against bases that were not orthonormal: the stored bond dimensions
    stayed above the Schmidt ranks (2 where a product state needs 1), and
    under a binding `maxBond` the cut discarded weight the state did not
    have to lose. `qft 6` on a basis state under `maxBond = 1` kept a
    squared norm of 1/16, and `qft 40` under `maxBond = 2` one of 6e-5,
    although every state on the way is a product state. Dense comparisons
    could not see it: without a cap the state vector was right. The suite's
    own `entangler` hid it too, since its state needs bond dimension 2 and
    the test took the larger stored number for the need. `compressRange`
    now brings the window to canonical form first.

The list names the functions of the time. In the present `QPP.Semantics.MPS.State`,
`svd_compact` is `decompose`, `addLocal` is `addWithin`, and `compressRange`
is `compress`. `supportInterval` is gone: `sumOn` takes the qubits of the
operator's support, and adds the scalars of the two states where there are
none. For item 14, a state carries the statistics again, in its field
`profile`. The two branches of a sum both carry the profile of the state
that they were computed from, and `sumOn` counts it once. `MPSTest`'s "C a
counts the controlled branch's SVD work" and "profiles add along Compose
paths" check that every decomposition is counted once.

## Backlog of invariants to add

Each item is a one-liner property that can be encoded as either an HUnit
case or a QuickCheck property over `RandomQOp`. The earlier backlog items
(simplifier preservation, adjoint distribution, algebraic structure, gate,
permutation, rotation and phase identities) now live in `AlgebraTest`.

**Simplifier fixpoints** — individual rules and `cleanop` are covered;
arbitrary combinations remain.

- `evalOp (simplifyFixpoint n rules op) ≈ evalOp op` for any rule list.

**Norm and trace preservation**

- `inner (apply U ψ) (apply U ψ) = inner ψ ψ` for unitary U (covered for SV
  by `StatevectorTest`; open for MPS)
- `Tr(U M U†) = Tr(M)`
- `|det U| = 1` for unitary U

**Under `Truncate` cfg in MPS** — now covered by `MPSTest` (bond cap,
profile population, loose-truncation agreement with the dense reference).

**Apply-path (state) properties** — useful once we want to test n > 4
qubits where full-matrix materialisation is expensive. `StatevectorTest` now
has these for SV, up to 8 qubits; they remain open for MPS.

- `apply (Tensor a b) (ket bs) = (apply a (ket b_a)) ⊗ (apply b (ket b_b))`
- `apply (Compose a b) ψ = apply a (apply b ψ)`
- Probabilities sum to 1 after a Born-rule measurement.

## Adding a property

1. Decide where it lives: cross-backend / general → `BackendValidation`;
   algebraic identities and rewrite rules → `AlgebraTest`; matrix-prep
   specific → `MatrixPrepTest`; MPS internals → `MPSTest`; measurement and
   sampling → `SamplingTest`; QFT → `QFTTest`; the state-vector semantics on
   its own → `StatevectorTest`; exact numbers and the exact semantics →
   `ExactTest`; the output for Quantinuum's tools → `HurgTest`.
2. Write the property as `forAll genQOpAt …` or against `RandomQOp` /
   `RandomMatrix` / `RandomVec` from the generators above.
3. Match matrices via the `(~~)` operator (L1 diff < `tol`), or `eqMat` in
   `AlgebraTest` to check under the three floating-point backends at once.
   Compare exact numbers, states and operators with `==`.
4. Register in the suite's `defaultMain` group.
