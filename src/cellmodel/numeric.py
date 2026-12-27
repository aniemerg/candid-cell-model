"""One step of an explicit Runge–Kutta pair, in plain Python.

The engine uses this only where a declared rate depends on an amount that is
changing. Everywhere else it advances amounts exactly, with fractions.

The method is the Dormand–Prince pair of orders five and four. The difference
between the two orders estimates the error of a step, and the caller chooses
the step so that the estimate stays inside the run's tolerance. A numerical
step is not a biological delay: nothing is sensed, published or decided at a
step.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence

Vector = list[float]
Slope = Callable[[float, Vector], Vector]

_C = (0.0, 1 / 5, 3 / 10, 4 / 5, 8 / 9, 1.0, 1.0)
_A: tuple[tuple[float, ...], ...] = (
    (),
    (1 / 5,),
    (3 / 40, 9 / 40),
    (44 / 45, -56 / 15, 32 / 9),
    (19372 / 6561, -25360 / 2187, 64448 / 6561, -212 / 729),
    (9017 / 3168, -355 / 33, 46732 / 5247, 49 / 176, -5103 / 18656),
    (35 / 384, 0.0, 500 / 1113, 125 / 192, -2187 / 6784, 11 / 84),
)
_B5 = (35 / 384, 0.0, 500 / 1113, 125 / 192, -2187 / 6784, 11 / 84, 0.0)
_B4 = (5179 / 57600, 0.0, 7571 / 16695, 393 / 640, -92097 / 339200, 187 / 2100, 1 / 40)


def step(slope: Slope, t: float, y: Sequence[float], h: float) -> tuple[Vector, Vector]:
    """Advance ``y`` from ``t`` to ``t + h``. Returns the new values and an error estimate."""
    stages: list[Vector] = []
    for i in range(7):
        point = [
            y[n] + h * sum(a * stages[j][n] for j, a in enumerate(_A[i]))
            for n in range(len(y))
        ]
        stages.append(slope(t + _C[i] * h, point))
    fifth = [y[n] + h * sum(b * k[n] for b, k in zip(_B5, stages)) for n in range(len(y))]
    fourth = [y[n] + h * sum(b * k[n] for b, k in zip(_B4, stages)) for n in range(len(y))]
    return fifth, [a - b for a, b in zip(fifth, fourth)]


def error(
    old: Sequence[float],
    new: Sequence[float],
    estimate: Sequence[float],
    relative: float,
    absolute: Sequence[float],
) -> float:
    """The largest estimated error of a step, as a multiple of what the tolerance allows.

    ``absolute`` is, for each amount, the error that counts as nothing. It is
    set from the size of that amount, so that the tolerance means the same
    whether an amount is written in moles or in attomoles.
    """
    worst = 0.0
    for a, b, e, floor in zip(old, new, estimate, absolute):
        allowed = floor + relative * max(abs(a), abs(b))
        if e == 0:
            continue
        if allowed == 0:
            return float("inf")  # an amount that has been nothing so far allows no error
        worst = max(worst, abs(e) / allowed)
    return worst


def next_step(h: float, err: float) -> float:
    """A step size expected to meet the tolerance, given how the last one did."""
    if err == 0.0:
        return h * 5.0
    return h * min(5.0, max(0.2, 0.9 * err ** (-1 / 5)))
