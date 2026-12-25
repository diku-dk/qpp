"""Run a program that QPP.Hurg wrote in Quantinuum's simulator.

    python hurg.py FILE SHOTS [SIMULATOR]

Checks the program for both machines, Helios and Sol, and prints how many shots
gave each value of the register c. The simulator is Quest, for state vectors,
or Stim, for any number of qubits but only Clifford gates. Needs the Python
packages hugr, selene-sim and selene-hugr-qis-compiler.
"""
import sys
from collections import Counter

from hugr.package import Package
from selene_hugr_qis_compiler import EmulatorState
from selene_sim import Quest, Stim, build

data = open(sys.argv[1], "rb").read()
for platform in ("helios", "sol"):
    EmulatorState.from_bytes(data, platform=platform)  # raises an error for an invalid program

module = Package.from_bytes(data).modules[0]
qubits = module[module.entrypoint].metadata["tket.hint.expected_qubits"]

simulator = {"Quest": Quest, "Stim": Stim}[sys.argv[3] if len(sys.argv) > 3 else "Quest"]

counts = Counter()
for shot in build(data).run_shots(simulator(random_seed=1), n_qubits=max(qubits, 1), n_shots=int(sys.argv[2])):
    c = dict(shot)
    counts["".join(str(int(c[f"c[{i}]"])) for i in range(len(c)))] += 1
for bits, count in counts.items():
    print(count, bits)
