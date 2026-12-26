# QPP.Hurg

QPP programs on Quantinuum's stack. The modules here compile a `Program` to
HUGR, the program representation that Quantinuum's tools read, and use it in
three ways:

- **run it** in Selene, the emulator of Quantinuum's machines, from Haskell;
- **write it to a file**, for their compiler and their machines;
- **call it** from programs in the languages guppy and BRAT.

```
                    ┌─ emulate ─────> Selene ────────> how often each outcome occurs
                    │
   Program ─────────┼─ showHugr ────> bell.hugr ─────> Quantinuum's compiler
                    │
   named Programs ──┼─ showGuppy ───> programs.py ───> import in guppy
                    │
                    ├─ showBrat ────> programs.brat ─> import in BRAT
                    └─ showLibrary ─> programs.hugr ─> link with BRAT and others
```

| Function | Type | Module |
|---|---|---|
| `emulate` | `Int -> Program -> IO (Map Outcomes Int)` | `QPP.Hurg.Emulate` |
| `emulateWith` | `Simulator -> Int -> Program -> IO (Map Outcomes Int)` | `QPP.Hurg.Emulate` |
| `showHugr` | `Program -> String` | `QPP.Hurg` |
| `showGuppy`, `showBrat`, `showLibrary` | `[(String, Program)] -> String` | `QPP.Hurg` |
| `toTket` | `QCirc -> QCirc` | `QPP.Hurg` |
| `tketGate` | `QOp -> Maybe (String, Maybe Rational)` | `QPP.Hurg` |

Everything but `emulate` and `emulateWith` is a pure function, and needs only
Haskell.

## Quick start

Install the emulator. This is done once, takes 900 MB, and needs Python 3.10 or
later ([more on this](#installing-the-emulator)):

```sh
cabal run InstallEmulator
```

Then run a Bell pair 1000 times:

```haskell
import QPP
import QPP.Hurg.Emulate

bell :: Program
bell = [Unitary (C X ∘ (H ⊗ I)), Measure [0,1]]

main :: IO ()
main = emulate 1000 bell >>= print
-- fromList [([0,0],493),([1,1],507)]
```

This is `exercises/Emulation.hs`: `cabal run Emulation` runs it, and `cabal repl
Emulation` opens it in GHCi, to try `emulate 1000` on other programs. For a
program of your own, put `MyProgram.hs` in `exercises/`, and add to `qpp.cabal`:

```
executable MyProgram
  import: exercises-common
  main-is: MyProgram.hs
```

## Running programs in the emulator

`emulate shots program` starts from the state |0…0⟩ and counts how often each
list of outcomes occurs. A list is the one that `evalProg` gives: the latest
measurement comes first, and the qubits of a single `Measure` keep their order.

```haskell
emulate 1000 [Initialize [0,1] [1,0], Measure [0,1]]
-- fromList [([1,0],1000)]

emulate 1000 [Initialize [0,1] [1,0], Measure [0], Measure [1]]
-- fromList [([0,1],1000)]
```

Use `Initialize` for other inputs. Here the adder of `Programs.QuantumAdder` adds
a register of 3 qubits, which holds 2, to one of 4 qubits, which holds 5:

```haskell
emulate 1000 [Initialize [0 .. 6] [0,1,0, 0,1,0,1], Unitary (addRegister 3 4), Measure [0 .. 6]]
-- fromList [([0,1,0,0,1,1,1],1000)]          010 is still 2, and 0111 is 7
```

A qubit can be measured, prepared again and used further, as in the repeaters of
`Programs.RepeaterProtocol`.

The emulator has two ways to compute quantum states:

| Simulator | Programs | Qubits |
|---|---|---|
| `Quest`, used by `emulate` | all | few: it stores the state vector, which doubles in size with each qubit |
| `Stim` | only Clifford gates: `H`, `X`, `Y`, `Z`, `SX`, `C X`, rotations by multiples of π/2, … | hundreds |

```haskell
ghz :: Nat -> Program
ghz n = [Unitary (H ⊗ Id (n-1))] ++ [ Unitary (k <@ C X @> (n-k-2)) | k <- [0 .. n-2] ] ++ [Measure [0 .. n-1]]

emulateWith Stim 1000 (ghz 50)      -- 506 times fifty zeros, 494 times fifty ones
```

The emulator has no noise. Its random seed is fixed, so the same call gives the
same counts.

## HUGR files

`showHugr` writes a program as a file that Quantinuum's tools read:

```haskell
import QPP
import QPP.Hurg

main :: IO ()
main = writeFile "bell.hugr" $ showHugr [Unitary (C X ∘ (H ⊗ I)), Measure [0,1]]
```

The file is in HUGR's text format, and does what `evalProg` does from the state
|0…0⟩:

- **Results.** The result `c[i]` is `outcomes !! i`, so the register `c`, read
  from left to right, is the list of outcomes. A program without a `Measure` has
  no results.
- **Phases.** A global phase cannot be observed and is left out. A phase under a
  control is relative, and is kept.
- **Permutations.** `Permute` takes no gate: the wires exchange their qubits.
- **Qubits.** The file says how many qubits it needs, ancillas included, as
  `tket.hint.expected_qubits`.

### In the emulator

`python/emulator.py` runs a file, also one that another tool wrote:

```sh
~/.cache/qpp/selene/bin/python python/emulator.py run 1000 Quest < bell.hugr
```

```
507 11
493 00
```

Each line is a count and the outcomes. A file that does not come from `showHugr`
may not say how many qubits it needs: give the number after `Quest`. If you use a
Python of your own with [`QPP_PYTHON`](#installing-the-emulator), start that one
here and below.

### In Quantinuum's compiler

The same Python has the compiler for their machines Helios and Sol:

```python
from selene_hugr_qis_compiler import EmulatorState

program = EmulatorState.from_bytes(open("bell.hugr", "rb").read(), platform="helios")   # or "sol"
print(program.compile_to_llvm_ir())
```

The first call fails if the program cannot be compiled for that machine. `emulate`
makes this check for both machines before it runs a program.

### On a machine

Quantinuum's machines are reached through their cloud service Nexus, with an
account and the Python package `qnexus`. **No QPP program has been submitted yet.**
The following is put together from
[Quantinuum's guide](https://docs.quantinuum.com/workflows/run-on-helios/) and the
source of `qnexus` 0.52.0, and has not been run:

```python
import qnexus as qnx

qnx.auth.login()                                          # opens the browser
qnx.context.set_active_project(qnx.projects.get_or_create("QPP"))
program = qnx.hugr.upload(open("bell.hugr", "rb").read(), name="bell")

noisy_emulator = qnx.models.HeliosConfig(system_name="Helios-1E",
                                         emulator_config=qnx.models.HeliosEmulatorConfig())
job = qnx.start_execute_job(programs=[program], n_shots=[100], n_qubits=2,
                            backend_config=noisy_emulator, name="bell")
qnx.jobs.wait_for(job)
print(qnx.jobs.results(job)[0].download_result().register_counts()["c"])
```

`n_qubits` is the number that the file says it needs. The machine itself is
`HeliosConfig(system_name="Helios-1")`. A run on it costs credits, which
`qnx.hugr.cost_confidence` estimates first.

## Calling QPP programs from other languages

QPP writes the quantum part of an algorithm, and another language does the rest.
The example is teleportation, whose corrections depend on the outcomes of a
measurement. A QPP `Program` cannot express that, but guppy and BRAT can.

Give each program a name, and write the files for the languages you use:

```haskell
import QPP
import QPP.Hurg

programs :: [(String, Program)]
programs = [ ("bell_pair",    [Unitary (C X ∘ (H ⊗ I))])
           , ("bell_measure", [Unitary ((H ⊗ I) ∘ C X), Measure [0,1]]) ]

main :: IO ()
main = do
  writeFile "programs.py"   (showGuppy programs)       -- for guppy
  writeFile "programs.brat" (showBrat programs)        -- for BRAT: the declarations,
  writeFile "programs.hugr" (showLibrary programs)     -- and the definitions
```

A program on n qubits with m measurements becomes a function that

- **takes n qubits**, in any state, and not only |0…0⟩;
- **returns m outcomes**, in the order of `evalProg`, and gives the n qubits back;
- **may use ancillas** while it runs. A comment in `programs.py` and
  `programs.brat` gives their number: count them when you say how many qubits the
  emulator needs.

A name starts with a letter, and contains letters, digits and underscores. A name
that means something else in the other language is an error.

### From guppy

[Guppy](https://github.com/quantinuum/guppylang) is Quantinuum's language inside
Python. Save this as `teleport.py`, next to `programs.py`:

```python
from guppylang import guppy
from guppylang.std.builtins import result
from guppylang.std.quantum import discard, measure, qubit, x, z
from programs import bell_measure, bell_pair, library

@guppy
def main() -> None:
    q, a, b = qubit(), qubit(), qubit()
    x(q)                               # teleport the state 1 from q to b
    bell_pair(a, b)
    m0, m1 = bell_measure(q, a)
    if m1:
        x(b)
    if m0:
        z(b)
    result("b", measure(b).read())
    discard(q)
    discard(a)

shots = main.emulator(n_qubits=3, libs=[library]).with_shots(1000).run()
print(shots.register_counts()["b"])    # Counter({'1': 1000})
```

`library` holds the definitions, and is passed on when the program is compiled.
Guppy needs Python 3.12 or later:

```sh
python3 -m venv guppy
guppy/bin/pip install guppylang==1.3.0
guppy/bin/python teleport.py
```

Guppy cannot put a control on a QPP function, or invert it. Do that in QPP, with
`C op` and `adj op`, and export the result under a name of its own.

### From BRAT

[BRAT](https://github.com/quantinuum/brat) imports the declarations, and is linked
with the definitions. Save this as `teleport.brat`, next to `programs.brat`:

```
open import programs

ext "tket.X" X :: { Qubit -o Qubit }
ext "tket.Z" Z :: { Qubit -o Qubit }

xIf :: { Bit, Qubit -o Qubit }
xIf = { true, q => X(q)
      | false, q => q }

zIf :: { Bit, Qubit -o Qubit }
zIf = { true, q => Z(q)
      | false, q => q }

main :: { Qubit, Qubit, Qubit -o Qubit, Qubit, Qubit }
main = { q, a, b =>
  let a, b = bell_pair(a, b) in
  let m0, m1, q, a = bell_measure(X(q), a) in
  q, a, zIf(m0, xIf(m1, b)) }
```

```sh
brat --run main --format program --link programs.hugr teleport.brat > teleport.hugr
~/.cache/qpp/selene/bin/python python/emulator.py run 1000 Quest 3 < teleport.hugr
```

`--format program` runs `main` on qubits in the state |0⟩ and measures those that it
returns. The third digit is the teleported qubit, which is always 1. The first two
are the outcomes of the Bell measurement, which are random:

```
245 011
249 001
262 111
244 101
```

- **This needs a version of BRAT that is not published yet.** BRAT's main branch
  has neither `--format` nor `--link`.
- A function takes its qubits one by one, and not as a `Vec(Qubit, n)`.
- BRAT leaves out operations without outputs, such as freeing a qubit. Return the
  qubit, as here.

### From other tools

`showLibrary` writes a HUGR module with a public function `qpp.f` for each program
`f`. Its type is `[qubit × n] → [bool × m, qubit × n]`. Any tool that can link HUGR
modules can call it.

## What happens to the operators

Tket has a fixed set of gates. `toTket` rewrites a circuit to them, and returns an
ordinary `QCirc`, which you can print, draw and evaluate:

```haskell
import QPP
import QPP.Hurg
import qualified QPP.QCirc as QC

main :: IO ()
main = QC.printQCircDiagram (toTket (QC.fromQOp (C (C (C X)))))
```

```
q0: ──●─────●──
      │     │
q1: ──●─────●──
      │     │
q2: ──┼──●──┼──
      │  │  │
q3: ──┼──⊕──┼──
      │  │  │
q4: ──⊕──●──⊕──
```

The new circuit is equal to the old one, global phase included. It may have more
wires, like `q4` here: ancillas, which hold |0⟩ before and after each of the old
gates.

`tketGate` lists the gates that Tket has: `X`, `Y`, `Z`, `H`, `SX`, `R X θ`, `R Y θ`,
`R Z θ`, `C X`, `C Y`, `C Z`, `C (R Z θ)` and `C (C X)`. Any other operator is made of
these. The [main README](../../../README.md#quantinuums-machines-and-simulators)
has a table of the rules, and [the note](../../../paper/hugr-backend.tex) on this
backend derives them and counts gates.

## Installing the emulator

`cabal run InstallEmulator` needs an internet connection and Python 3.10 or later, on
Linux, macOS 15 or later, or Windows. It has been tested on Linux only. On Debian and
Ubuntu, install the package `python3-venv` first.

- **Another Python.** The installer uses the first recent one of `python3`, `python`
  and `python3.13` to `python3.10`. To choose one, name it:

  ```sh
  QPP_PYTHON=/path/to/python3.12 cabal run InstallEmulator
  ```

  In PowerShell, first set it with `$env:QPP_PYTHON = "C:\path\to\python.exe"`.
- **A Python that has the emulator.** If `QPP_PYTHON` names a Python with the right
  versions of Quantinuum's packages, `emulate` uses that one, and nothing has to be
  installed. The right versions are at the top of `python/emulator.py`. In December
  2026, installing guppy as [above](#from-guppy) brings the same ones, so
  `QPP_PYTHON` can name that Python.
- **Removing it.** All files are in the folder `.cache/qpp` of your home folder.
  Delete the folder to remove the emulator.

## When something goes wrong

| Message | Meaning |
|---|---|
| `Quantinuum's emulator is not installed` | Run `cabal run InstallEmulator`. This also appears if the Python that it was installed with is gone. |
| `Quantinuum's emulator failed, with the message above` | The reason is in the lines before, from Quantinuum's tools. With `Stim`, it is often a gate that is not Clifford. |
| `QPP.Hurg: ArityMismatch …`, `QPP.Hurg: UnprovenHermitian …` | `typeCheck` rejects an operator: the sizes do not fit, or the axis of a rotation is not known to be Hermitian. |
| `QPP.Hurg: an operator on 1 of 2 qubits` | Each `Unitary` acts on all qubits of the program. Fill up with `Id k`, or use `k <@ op @> l`. |
| `QPP.Hurg: not a name for a function, or used twice` | See the rules for names [above](#calling-qpp-programs-from-other-languages). |
| BRAT's output fails with `requires extension qpp` | `--link programs.hugr` is missing. |

## Files

| File | Content |
|---|---|
| `src/QPP/Hurg.hs` | the translation: `toTket` for operators, and the writers of HUGR, guppy and BRAT |
| `src/QPP/Hurg/Emulate.hs` | `emulate` |
| `src/QPP/Hurg/Selene.hs` | how the emulator is found, installed and started |
| `python/emulator.py` | the Python side of it |
| `exercises/Emulation.hs`, `exercises/InstallEmulator.hs` | the two commands of the quick start |
| `test/HurgTest.hs`, `test/HurgApplications.hs` | the tests: `cabal run HurgTest` |
| `test/use_guppy.py`, `test/use_qpp.brat` | guppy and BRAT programs that call QPP |
| `paper/hugr-backend.tex` | how the translation works, why it is correct, and larger applications |

The tests compare each translated program with QPP's own semantics. They need only
Haskell. With the emulator, guppy or BRAT installed, they use those too, and they
say what they leave out.

This backend began as a prototype written with Mark Koch of Quantinuum in January
2026.
