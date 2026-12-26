"""Guppy programs that call functions written by QPP.

    python use_guppy.py < MODULE

MODULE is the output of showGuppy for the programs in HurgTest. Each guppy program
has one right answer. Needs the Python package guppylang.
"""
import sys
import tempfile
from collections import Counter
from pathlib import Path

from guppylang import guppy
from guppylang.std.angles import pi
from guppylang.std.builtins import array, result
from guppylang.std.quantum import discard, h, measure, measure_array, qubit, ry, rz, x, z

folder = tempfile.TemporaryDirectory()
tempfile.tempdir = folder.name  # the emulator leaves its files there, to be removed at the end
Path(folder.name, "programs.py").write_text(sys.stdin.read())
sys.path.insert(0, folder.name)
from programs import bell_measure, ccch, iqft3, library, mod, prepared, qft3


@guppy
def teleport() -> None:
    """The corrections depend on the outcomes, which QPP cannot express."""
    q, a, b = qubit(), qubit(), qubit()
    ry(q, pi / 3)
    m0, m1 = bell_measure(q, a, b)
    if m1:
        x(b)
    if m0:
        z(b)
    ry(b, -pi / 3)
    result("b", measure(b).read())
    discard(q)
    discard(a)


@guppy
def fourier() -> None:
    """The Fourier transform of 5, which is |101>, undone by guppy's own gates."""
    qs = array(qubit() for _ in range(3))
    x(qs[0])
    x(qs[2])
    qft3(qs[0], qs[1], qs[2])
    phase = 5 * pi
    for i in range(3):
        rz(qs[i], -phase)
        h(qs[i])
        phase = phase / 2
    a, b, c = measure_array(qs)
    result("a", a.read())
    result("b", b.read())
    result("c", c.read())


@guppy
def inverse_fourier() -> None:
    """The Fourier transform of 5, prepared by guppy's own gates, and undone."""
    qs = array(qubit() for _ in range(3))
    phase = 5 * pi
    for i in range(3):
        h(qs[i])
        rz(qs[i], phase)
        phase = phase / 2
    iqft3(qs[0], qs[1], qs[2])
    a, b, c = measure_array(qs)
    result("a", a.read())
    result("b", b.read())
    result("c", c.read())


@guppy
def ancillas() -> None:
    """H under three controls that are 1, undone by guppy's own H."""
    a, b, c, t = qubit(), qubit(), qubit(), qubit()
    x(a)
    x(b)
    x(c)
    ccch(a, b, c, t)
    h(t)
    result("t", measure(t).read())
    result("a", measure(a).read())
    result("b", measure(b).read())
    result("c", measure(c).read())


@guppy
def preparation() -> None:
    """`prepared` prepares |10>, whatever it gets, measures the first qubit, and flips it.
    `mod` does nothing."""
    a, b = qubit(), qubit()
    h(a)
    h(b)
    result("m", prepared(a, b))
    mod()
    result("a", measure(a).read())
    result("b", measure(b).read())


for program, qubits, answer in [
    (teleport, 3, {"b": 0}),
    (fourier, 3, {"a": 0, "b": 0, "c": 0}),
    (inverse_fourier, 3, {"a": 1, "b": 0, "c": 1}),
    (ancillas, 5, {"t": 0, "a": 1, "b": 1, "c": 1}),
    (preparation, 2, {"m": 1, "a": 0, "b": 0}),
]:
    shots = program.emulator(n_qubits=qubits, libs=[library]).with_seed(1).with_shots(200).run()
    counts = Counter(tuple((name, int(value)) for name, value in shot.entries) for shot in shots.results)
    if counts != {tuple(answer.items()): 200}:
        sys.exit(f"{program.wrapped.name}: {answer} expected, but {counts}")
