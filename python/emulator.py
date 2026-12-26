"""Quantinuum's emulator Selene, as QPP.Hurg.Selene installs and calls it.

    python emulator.py check                   succeeds if this Python has the emulator
    python emulator.py install                 installs the emulator in this Python
    python emulator.py run SHOTS SIMULATOR [QUBITS]
                                               runs the HUGR program on the standard input

`run` checks the program for both machines, Helios and Sol, and prints how many
shots gave each list of results. The simulator is Quest, for state vectors, or
Stim, for any number of qubits but only Clifford gates. A program by QPP says how
many qubits it needs. For other programs, give the number.
"""
import os
import signal
import subprocess
import sys
from collections import Counter
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path
from tempfile import TemporaryDirectory

PACKAGES = {"hugr": "0.18.10", "selene-sim": "0.3.8", "selene-hugr-qis-compiler": "0.5.4"}


def check():
    try:
        found = {name: version(name) for name in PACKAGES}
    except PackageNotFoundError:
        found = {}
    sys.exit(found != PACKAGES)


def install():
    pip = [sys.executable, "-m", "pip", "install", "--no-cache-dir", "--disable-pip-version-check", "--only-binary=:all:"]
    # Pip leaves its temporary files behind when it is stopped. Here they are part of
    # the unfinished installation, which is removed.
    with TemporaryDirectory(dir=sys.prefix) as folder:
        done = subprocess.run(pip + [f"{name}=={number}" for name, number in PACKAGES.items()],
                              env={**os.environ, "TMPDIR": folder})
    if done.returncode != 0:
        sys.exit("\nIf there is no version for this Python, which is "
                 f"{sys.version.split()[0]}, name another one in the variable QPP_PYTHON.")


def run(shots, simulator, qubits=None):
    from hugr.package import Package
    from selene_hugr_qis_compiler import EmulatorState
    from selene_sim import Quest, Stim, build

    data = sys.stdin.buffer.read()
    for platform in ("helios", "sol"):
        EmulatorState.from_bytes(data, platform=platform)  # raises an error for an invalid program
    if qubits is None:
        module = Package.from_bytes(data).modules[0]
        qubits = module[module.entrypoint].metadata["tket.hint.expected_qubits"]

    # The emulator compiles the program. Its files go to a folder that is removed at
    # the end, also after an interruption, and those that it keeps to QPP's folder.
    exit_when_interrupted()
    os.environ["ZIG_GLOBAL_CACHE_DIR"] = str(Path.home() / ".cache" / "qpp" / "zig")
    with TemporaryDirectory(prefix="qpp_", ignore_cleanup_errors=True) as folder:
        shown = build(data, build_dir=Path(folder)).run_shots(
            {"Quest": Quest, "Stim": Stim}[simulator](random_seed=1), n_qubits=max(int(qubits), 1), n_shots=int(shots))
        counts = Counter(bits(dict(shot)) for shot in shown)
    for outcomes, count in counts.items():
        print(count, outcomes)


def exit_when_interrupted():
    """Exit at the first signal, and ignore later ones, so that they don't stop the cleaning up."""
    signals = [getattr(signal, name) for name in ("SIGINT", "SIGTERM", "SIGHUP") if hasattr(signal, name)]

    def leave(*_):
        for each in signals:
            signal.signal(each, signal.SIG_IGN)
        sys.exit(1)

    for each in signals:
        signal.signal(each, leave)


def bits(results):
    """The results of one shot, in the order of their numbers: QPP calls them c[0], c[1], ..., and BRAT r0, r1, ..."""
    return "".join(str(int(results[name])) for name in sorted(results, key=lambda name: int(name.strip("cr[]"))))


command, *arguments = sys.argv[1:]
{"check": check, "install": install, "run": run}[command](*arguments)
