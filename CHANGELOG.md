# Changelog

## Unreleased

### Programs for Quantinuum's machines and simulators

The new module `QPP.Hurg` writes a `Program` in the text format of HUGR, which
Quantinuum's compiler Tket and simulator Selene read. `showHugr` gives the
text. `toTket` rewrites a `QCirc` to the gates of Tket, with ancillas where
they are needed. `emulate`, from the new module `QPP.Hurg.Emulate`, runs a
program in Selene and counts its outcomes. `cabal run InstallEmulator` installs
Selene, which needs Python 3.10 or later.

Programs can also be called from other languages. `showLibrary` writes them as
functions in a HUGR file, `showGuppy` as a Python module for guppy, and
`showBrat` writes the declarations that a BRAT program imports.

`src/QPP/Hurg/README.md` is the guide, with examples. The README section
"Quantinuum's machines and simulators" has the rules of the translation.

### Exact amplitudes, and numbers that come with the backend

`QPP.Semantics.Matrix.Exact` and `QPP.Semantics.Statevector.Exact` are the
matrix and the state-vector backend without rounding. Their amplitudes are built
from cyclotomic numbers, Σ c·e^{iπq} with rational c and q (the new module
`QPP.Numbers.Exact.Cyclo`), and from square roots of positive real numbers. A
number is a fraction of two of these (the new module `QPP.Numbers.Exact`), and
a state or an operator is a matrix of them over one denominator. So no quotient
is written out, and normalizing a state changes its denominator only. Two
numbers, states or operators are equal exactly when `==` says so. They have the
names of the other backends, so a program changes to them with one import line.
The README section "Exact amplitudes" lists what differs.

To make this possible, the numbers now come with the backend and not with the
syntax. Every backend exports `ComplexT`, `RealT`, `:+`, `realPart`,
`imagPart`, `magnitude`, `cisPi`, `cosPi` and `toDouble`.

| What | Before | Now |
|---|---|---|
| `ComplexT`, `RealT` | exported by `QPP` | exported by each backend. Code without a backend imports them from the new module `QPP.Numbers.Floating` |
| `:+`, `realPart`, `imagPart`, `magnitude` | from `Data.Complex` | also exported by each backend. A program that imports `Data.Complex` still compiles with the floating-point backends, but its names clash with those of the exact one |
| e^{iπq} | `cisPi` of `QPP.MPS` | `cisPi`, exported by each backend |
| The complex conjugate | `conjugate` of `Data.Complex` | also `adj` |
| `piRadians` | exported by `QPP.Semantics` | removed; use `cisPi` |
| `RNG` | `[RealT]` | `[Double]` |
| `HilbertSpace` | `Scalar v ~ Complex (Realnum v)` | `Scalar v` is in the new class `ComplexNumber`, whose type `Realnum` is that of its real numbers. `normalize` has a default definition too |

An instance of `HilbertSpace` leaves out `type Realnum`. A program that is to
run on the exact backends too writes `RealT`, not `Double`, for its lengths and
probabilities.

### One definition of the semantics for all numbers

The meaning of an operator, a measurement and a program is now defined once, in
`QPP.Semantics`, for any type of operators in the class `Semantics`.
`QPP.Semantics.Matrix` says how matrices of `hmatrix` are composed, tensored and
added, `QPP.Semantics.Matrix.Generic` does so for matrices of any numbers, and
`QPP.Semantics.Statevector` for functions on states. All code that evaluates
programs is now under `QPP.Semantics`, that of the MPS backend too. The classes
`Operator` and `HilbertSpace` and those they build on are in the new module
`QPP.Algebra`, which `QPP` still re-exports. The README section "How the modules
fit together" gives an overview.

| What | Before | Now |
|---|---|---|
| The module `QPP.MPS` | | renamed to `QPP.Semantics.MPS.State`. The entries below use the old name |
| The module `QPP.MPS.Diagonal` | | renamed to `QPP.Semantics.MPS.Diagonal` |
| `SparseMat` | `QPP.Semantics` | `QPP.Semantics.Matrix` |
| `OpT` of the state-vector backend | a type of its own | `Action CMat`, with the constructor `Action` |
| `ii`, `one`, `zeros`, `realM`, `imagM`, `realMI`, `imagMI` | `QPP.Semantics.Matrix` | removed |
| Measuring a state that is not normalized, in the matrix and state-vector backends | an error | the outcomes have the probabilities of the normalized state. The zero vector is an error |
| `normalize` | returns a state shorter than 1e-12 as it is | does so only for the zero vector, except in the MPS backend |

### The site matrices of a matrix product state are applied from right to left

The amplitude of the bit string b₀…bₙ₋₁ is now the matrix product
`scalar · Aₙ₋₁^{bₙ₋₁} ⋯ A₁^{b₁} A₀^{b₀}`, with the matrix of qubit 0 on the
right. It was `scalar · A₀^{b₀} A₁^{b₁} ⋯ Aₙ₋₁^{bₙ₋₁}`. A matrix of
`QPP.MPS.Site` is the transpose of what it was: it has one column for each
value of the bond before its site and one row for each value of the bond
after it, so a site matrix maps the old bond to the new one, as an operator
maps a ket.

| What | Before | Now |
|---|---|---|
| The matrices of site 0 | one row | one column |
| The matrices of site n-1 | one column | one row |
| `bondDimensions` | the number of rows of each site | the number of columns of each site, the same numbers |
| A left-canonical site | A⁰†A⁰ + A¹†A¹ = I | A⁰A⁰† + A¹A¹† = I |
| A right-canonical site | A⁰A⁰† + A¹A¹† = I | A⁰†A⁰ + A¹†A¹ = I |
| The sum of two chains at the sites l..r (`stack`) | `[A B]` at site l, `[A; B]` at site r | `[A; B]` at site l, `[A B]` at site r |
| `Automaton` and `showTikZAutomaton` | entry `(r, c)` is an arrow from state `r` to state `c` | entry `(r, c)` is an arrow from state `c` to state `r` |
| `fromDiagMPS` | a row at the first site, a column at the last | a column at the first site, a row at the last |

Left and right still name places in the chain, where qubit 0 is on the left.
The states, the bond dimensions, the centre and every function that takes
qubits or positions of sites are unchanged. Code that builds a `Site` by hand
or reads the fields `a0` and `a1` has to transpose its matrices.

### `applyOp` is a name of every backend

Every backend defines `applyOp :: QOp -> StateT -> StateT`, with
`applyOp e = apply (evalOp e)`. A program that uses it changes its backend
with its import, as for the other names of the backend convention. A state
on another number of qubits than the operator is an error in every backend.

| Backend | Before | Now |
|---|---|---|
| `QPP.Semantics.Matrix` | `applyUnitary` | renamed to `applyOp` |
| `QPP.Semantics.Statevector` | `applyOp` | unchanged |
| `QPP.Semantics.MPS` | no such function. `apply` ignored the arity of its operator and applied it to the first qubits of a longer state | `applyOp`. `apply` and `applyProfiled` raise an error for a state on another number of qubits, and with them the unitary steps of `evalProg` |

An operator on fewer qubits than the state has to be padded for the MPS
backend, as for the other two: a phase on a state of n qubits is
`Phase θ ⊗ Id n`, not the bare `Phase θ`, which is an operator on no qubits.

### The MPS semantics is one structural recursion over five operations

`QPP.Semantics.MPS.applyAt :: Int -> QOp -> MPS -> MPS` evaluates an operator
in the form of the state-vector semantics' `applyOp`, with one rule for each
constructor. It replaces `evalOpAt`, which ran in `Writer Profile` and had
separate code paths for rotations about Pauli words. The rules use five
operations of `QPP.MPS`: `scale`, `gate`, `project`, `permute` and `sumOn`.

| What | Before | Now |
|---|---|---|
| Statistics of a run | threaded through the evaluation in `Writer Profile` | carried by the state in the new field `profile` of `MPS`; every decomposition adds to it. The two terms of a sum both carry the profile of the state that they were computed from, and `sumOn` counts it once |
| `runOp` of `OpT` | `MPS -> (MPS, Profile)` | `MPS -> MPS`; `applyProfiled` returns the profile as before |
| `R u θ` | evaluated for a Pauli word `u`, also with `Phase` and `Adjoint` in it | evaluated as cos(πθ/2) − i sin(πθ/2) u for every axis; a rotation about a bare `X`, `Y` or `Z` is a gate, as before |
| Matrices of `X`, `Y`, `Z`, `H`, `SX` and of a rotation about `X`, `Y` or `Z` | defined a second time in the MPS semantics | taken from the matrix semantics |
| The sum of two states without sites | not handled | the sum of the scalars |
| Where a sum is compressed | from the first to the last site of the operator's support, by a separate case for each constructor | the same sites, from `op_support` of the operator in one place |

A state outside a run has an empty `profile`: `apply`, `applyProfiled`,
`.+`, `⊗` and `measure1` return such states, so equal states compare equal
as before.

For every operator that was evaluated before, the states, the bond
dimensions, the position of the centre and the profile are unchanged, up to
rounding in the amplitudes and the discarded weight.

Renamed in `QPP.MPS`: `svd_compact` is `decompose`; `moveRight` and
`moveLeft` are `step`; `compressRange` is `compress`; `addLocal` is
`addWithin`; `apply1Logical` is `gate`; `projectCtrl` is `project`;
`applyPermute` is `permute`; `scaleMPS` is `scale`; `normalizeSiteOrder` is
`inQubitOrder`. `Interval` is gone: a range of sites is a pair.
`addWithin` takes the positions at which its two states may differ, as a
list, and adds their scalars where the list is empty. `sumOn` is `addWithin`
at the sites of the given qubits, and `countingOnce` holds its correction of
the profile.
`QPP.Semantics.MPS` exports `applyAt` and no longer exports `evalOpAt`,
`compressRange` and `Interval`.

### The MPS semantics compresses a sum in canonical form

`compressRange`, which `addLocal` runs after it has stacked the sites of two
states, now makes two sweeps: right to left with exact SVDs, which brings the
window to canonical form, then left to right with the configured truncation.
Before, it truncated in a single sweep over sites that were not isometries.

| What | Before | Now |
|---|---|---|
| Stored bond dimensions after a sum, a control or a rotation | could exceed what the state needs: `[1,2,2,2,2,1]` for `qft 6` on a basis state | the Schmidt ranks, up to the threshold of the configuration: `[1,1,1,1,1,1]` |
| A binding `maxBond` | could discard weight the state did not have to lose: squared norm 1/16 for that state under `maxBond = 1` | keeps the largest Schmidt values at each cut; that state loses nothing |
| `discardedWeight`, `normError` | not the error of the cuts | each cut's discarded weight is its squared error, and `normError` bounds the distance from the exact state |
| SVDs per sum over a window of w sites | w − 1 | 2(w − 1) |
| `maxBondDim` of a `Profile` | largest bond dimension left by an SVD | the same; the exact sweep does not count toward it |

States computed without a cap are the same vectors as before. `MPSTest` has
the new cases and properties; its `entangler` was given two rotations, since
the old one's state needs only bond dimension 2.

Under `Exact`, every singular value above the machine precision times the
largest is kept. For a state whose singular values fall off fast, the stored
bond dimension then depends on where they reach that size: 15 after `qft 24`
on a product state of superpositions, of which 10 exceed 1e-10 of the
largest. The exact Schmidt rank of that state is larger still. A
configuration with a threshold, such as `approxCfg 100000 1e4`, stores 10.

### Diagrams of matrix product states

`QPP.PrettyPrint.MPS` is a new module, re-exported by `QPP.Semantics.MPS`. It
prints TikZ fragments for the styles in `latex/qpp-tikz.sty`.

| Function | Draws |
|---|---|
| `showTikZSites sites` | a list of `Site`s as a tensor diagram: nodes, bonds with their dimensions, physical legs |
| `showTikZMPS state` | a stored `MPS` with its canonical form (isometries half-filled toward the center) and the logical qubit on each leg |
| `showTikZAutomaton sites` | the site matrices as a weighted automaton unrolled over the bit string |
| `showTikZRows cuts rows` | several such rows (`Sites`, `Stored`, `Automaton`) on one grid, with dotted cuts at the given bonds |

The umbrella module `QPP` does not export them. `latex/qpp-tikz.sty` gains the
styles `qpp/tn/...` and `qpp/au/...` and loads the TikZ library `arrows.meta`.
The gallery (`make -C latex`) has a page of examples, and the new suite
`MPSDiagramTest` covers the printer.

### The state-vector backend is replaced

`QPP.Semantics.Statevector` is a new module with the same backend names
(`StateT`, `OpT`, `ket`, `evalOp`, `apply`, `measure1`, `evalStep`,
`evalProg`). It defines the semantics by one rule per constructor of `QOp`,
on `hmatrix`, in 181 lines against the 621 of the `massiv` module. Programs
that only use the backend names need no change.

| What | Before | Now |
|---|---|---|
| `StateT` | a `massiv` array | `CMat`, the state type of `QPP.Semantics.Matrix` |
| Rotation axes | Pauli strings (with `Phase`, `Permute`, `∘`, `Adjoint`) | any Hermitian operator |
| `OpT` | a closure with `n_qubits` only | also an `Operator` and a `HilbertSpace`: `<>`, `∘`, `⊗`, `⊕`, `adj`, `.*`, `.+`, `.-`, `inner`, `norm`. `adj`, `inner` and `norm` form the operator's matrix |
| The `massiv` module | `src/QPP/Semantics/Statevector.hs` | `attic/StatevectorMassiv.hs`; not built |
| `HasWork`, `toWork`, `fromWork` | in `QPP.Semantics`; used only by the `massiv` module | removed |
| `massiv` | a dependency of the library | not needed |
| Tests | cross-backend suites | those, and the new suite `StatevectorTest` |

`applyOp e ψ` takes a state ψ of exactly the qubits of `e`, like `apply`;
another size is an error. Until 2026-11-17 it also accepted a state of more
qubits, acted on the first ones and carried the rest along. Write `e ⊗ Id p`
for that now. The columns of ψ may still be several states side by side, and
`applyOp e ψ` is then the matrix product `M(e) ψ`.

### Rotations have one formula in every backend

`R a θ` evaluates to `cos t·I − i sin t·A`, with `t = πθ/2` and `A` the
matrix of the axis `a`. For a Hermitian axis, such as a Pauli string or `H`,
`A² = I` and this is `exp(−it·A)`, as before.

| Backend | Before | Now |
|---|---|---|
| `QPP.Semantics.Matrix` | the matrix exponential `exp(−it·A)` | `cos t·I − i sin t·A` |
| `QPP.Semantics.MPS` | for an axis `φ·P`, with `P` a Pauli string: `cos(tφ)·I − i sin(tφ)·P`, which is `exp(−it·A)` | `cos t·I − i sin t·φP` |

The results differ only for an axis that is not Hermitian, such as
`Phase q ⊗ X` with `q` not an integer. On such an axis the matrix and MPS
backends gave `exp(−it·A)`, and the state-vector backend gave the formula,
which is then a different matrix. All three now give the formula.

### Classical bits have a type of their own

`Bit` is the type of a classical bit. It is defined in the new module
`QPP.Bit` and comes with `import QPP`. It replaces `Int` in `ket` and `Bool`
in `Initialize` and in measurement outcomes. A bit is written `0` or `1` and
prints that way. `+` and `*` on bits are arithmetic modulo 2, so `+` is
exclusive or.

| What | Before | Now |
|---|---|---|
| `ket` | `[Int] -> StateT`; `ket [0,2]` gave a wrong vector | `[Bit] -> StateT`; `ket [0,0,1]` is unchanged, `ket [0,2]` is the error "2 is not a bit" |
| `Initialize` | `Initialize [0,2] [False,True]` | `Initialize [0,2] [0,1]` |
| `Outcomes` | `[Bool]`, printed as `[False,True]` | `[Bit]`, printed as `[0,1]` |
| A test on an outcome | `if b then …`, `bits == [True]` | `if b == 1 then …`, `bits == [1]` |
| Exclusive or of two bits | `xor a b`, `a /= b` | `a + b` |
| `measureProjection n k v` | `v :: Int` | `v :: Bit`; `measureProjection n k 0` is unchanged |
| `toBits`, `toBits'`, `fromBits` in `QPP.Util` | lists of `Int` | lists of `Bit` |
| Tests | | the new suite `BitTest` |

To convert: `Bit (x > y)` makes a bit from a `Bool`, and the pattern `Bit b`
gives the `Bool` back. `fromEnum b` is the `Int` 0 or 1, and `fromIntegral n`
makes a bit from an integer that is 0 or 1. `Bit` is an instance of `NFData`,
so `force` and `deepseq` work on outcomes as before; the library now depends
on `deepseq` for that.

The sum of a list of bits is its parity. To count the ones, write
`length (filter (== 1) bits)`. GHC does not know that 0 and 1 are all the
bits, so a function defined by the two cases `f 0` and `f 1` is reported as
incomplete: write the second case as `f _`.

## 0.1.0.0 — QPP (2026-09)

HQPlayground (the ATPL 2025/26 "HQP" framework, v3) becomes QPP, the Quantum
Programming Playground. Same language and semantics; new package name, module
layout, and cabal setup. If you have code written against HQP v3, this is the
map.

### Package and directories

| Before | After |
|---|---|
| `HQPlayground/`, package `hqp`, `library core` | `qpp/`, package `qpp`, default library (`build-depends: qpp`) |
| `HQPlayground/exe/` | `qpp/exercises/` |
| test executables (`cabal run X`) | `test-suite` stanzas: `cabal test all` runs all six; `cabal run X -- <tasty opts>` still works |
| cabal commands from inside the package dir only | root `cabal.project`; commands work from the repo root or `qpp/` |

### Modules

| Before | After |
|---|---|
| `HQP` | `QPP` — re-exports `QPP.Syntax`, `QPP.Rewrite`, `QPP.PrettyPrint` only (no `Util`, no backend) |
| `HQP.QOp` (re-exported Syntax, Simplify, HelperFunctions) | dissolved — `import QPP` covers Syntax and Rewrite; the helpers need an explicit `import QPP.Util` |
| `HQP.QOp.Syntax` | `QPP.Syntax` |
| `HQP.QOp.Simplify` | `QPP.Rewrite` |
| `HQP.QOp.HelperFunctions` | split: see "Symbols" below |
| — | `QPP.Semantics` (new) — the backend *convention* + shared `evalStepWith`/`evalProgWith`. There is no backend class; the `SemanticsBackend` sketch was never in the build and lives in `limbo/Semantics.hs` |
| `HQP.QOp.MatrixSemantics` | `QPP.Semantics.Matrix` |
| `HQP.QOp.StatevectorSemantics` | `QPP.Semantics.Statevector` |
| `HQP.QOp.MPSSemantics` | `QPP.Semantics.MPS` |
| `HQP.QOp.MPS` | `QPP.MPS` |
| `HQP.QOp.DiagMPS` | `QPP.MPS.Diagonal` |
| `HQP.QOp.StabilizerSemantics` | `QPP.Semantics.Stabilizer` (exercise hole) |
| `HQP.PrettyPrint`, `.PrettyOp`, `.PrettyMatrix` | `QPP.PrettyPrint`, `.Op`, `.Matrix` |
| `Programs.*` | unchanged |

### Symbols

| Symbol | Was in | Now in |
|---|---|---|
| `op_dimension`, `op_support`, `step_qubits`, `prog_qubits`, `dagger` | `HelperFunctions` | `QPP.Syntax` |
| `evalStepWith`, `evalProgWith`, `evalStepWithW`, `evalProgWithW` | `HelperFunctions` | `QPP.Semantics` |
| `Convertible`, `SparseMat` | `Syntax` | `QPP.Semantics` |
| `HasWork` | `StatevectorSemantics` | `QPP.Semantics`, generalised with an associated type `Work t` |
| `CMatable` | `MatrixSemantics` | removed — use `Convertible _ CMat` (`to`) |
| `invertPerm` | `HelperFunctions` | `QPP.Util.permInvert` |
| bits / permutations / folds (`toBits`, `permApply`, `foldBalanced`, …) | `HelperFunctions` | `QPP.Util` (hmatrix-free; not re-exported by `QPP`, import it explicitly) |
| `split2x2`, `split2x1`, `split1x2`, `firstBelow` | `HelperFunctions` | `QPP.MPS` |

### Typical import block, before and after

```haskell
-- HQP v3
import HQP
import HQP.QOp.MPSSemantics

-- QPP
import QPP
import QPP.Semantics.MPS
import QPP.Util (toBits)        -- only if you use the helpers
```
