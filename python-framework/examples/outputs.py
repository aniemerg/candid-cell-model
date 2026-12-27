"""Text the package prints, saved so that the guide can show it.

    uv run python -m examples.outputs

Each entry is a file under ``examples`` and the call that produces its text.
A test fails when a saved file differs from what the package prints now.
"""

from __future__ import annotations

from collections.abc import Callable
from pathlib import Path

from cellmodel import Diagnostic, Known, T, lost_answers, plain

HERE = Path(__file__).resolve().parent


def _render(found: tuple[Diagnostic, ...]) -> str:
    return "\n\n".join(d.render() for d in found) + "\n"


def _tie() -> str:
    from examples.ch17_marker.run import tie

    return _render(tie.check())


def _lost() -> str:
    from examples.ch17_marker.run import final_amount_only, first_start

    return _render(lost_answers(first_start, final_amount_only))


def _table(*rows: tuple[object, ...]) -> str:
    """Rows of text in aligned columns. The first row is the heading."""
    cells = [[str(c) for c in row] for row in rows]
    widths = [max(len(row[i]) for row in cells) for i in range(len(cells[0]))]
    lines = ["  ".join(c.ljust(w) for c, w in zip(row, widths)).rstrip() for row in cells]
    return "\n".join(lines) + "\n"


def _answer(found: object, places: int = 0) -> str:
    """An answer as text. A known quantity is written as a reader would write it."""
    from cellmodel import Known, Quantity, plain

    if isinstance(found, Known) and isinstance(found.value, Quantity):
        return plain(found.value, places)
    return str(found)


def _listed(*groups: tuple[str, tuple[tuple[str, object], ...]]) -> str:
    """A heading, then one indented line for each question and its answer."""
    lines: list[str] = []
    for heading, answers in groups:
        lines.append(heading)
        width = max(len(q) for q, _ in answers)
        lines += [f"  {q.ljust(width)}  {a}" for q, a in answers]
    return "\n".join(lines) + "\n"


def _rates() -> str:
    from cellmodel import Run, Supplied, amol
    from examples.ch07_functions.run import (
        R,
        no_control,
        on_production,
        on_removal,
        scale_production,
        scale_removal,
        turnover,
    )

    def row(label: str, at: Run, given: Supplied) -> tuple[object, ...]:
        return (
            label,
            _answer(at.rate(turnover.make, given)),
            _answer(at.rate(turnover.remove, given)),
        )

    return _table(
        ("supplied state", "make", "remove"),
        row("no control, R = 4 amol", no_control, {}),
        row("no control, R = 5 amol", no_control, {R: 5 * amol}),
        row(
            "scale production, switch on, R = 5 amol",
            scale_production,
            {R: 5 * amol, on_production.switch: True},
        ),
        row(
            "scale removal, switch on, R = 5 amol",
            scale_removal,
            {R: 5 * amol, on_removal.switch: True},
        ),
    )


def _two_controls() -> str:
    from examples.ch07_functions.run import two_controls

    return _render(two_controls.check())


def _no_policy() -> str:
    from examples.ch10_sharing.run import no_policy

    return _render(no_policy.check())


def _grants() -> str:
    from cellmodel import Known, U
    from examples.ch10_sharing.run import (
        four_priority,
        four_proportional,
        other,
        supply,
        synthesis,
        two_proportional,
    )

    rows: list[tuple[object, ...]] = [("start and policy", "synthesis", "other")]
    for label, at, given in (
        ("four, proportional", four_proportional, {}),
        ("two, proportional", two_proportional, {}),
        ("four, first claimant has priority", four_priority, {}),
        ("empty, proportional", four_proportional, {supply: 0 * U}),
    ):
        found = at.grants(supply, given)
        assert isinstance(found, Known)
        rows.append((label, found.value[synthesis.use.key], found.value[other.use.key]))
    return _table(*rows)


def _charge() -> str:
    from examples.ch13_physics.run import net_outward_charge

    return _table(
        ("net positive charge outward", "for each unit of"),
        *((f"{net:+}", key) for key, net in sorted(net_outward_charge.items())),
    )


def _pump_rates() -> str:
    from cellmodel import Run, Supplied, amol
    from examples.ch13_physics.run import atp, no_capacity, pump, sodium_return, two_seconds

    def row(label: str, at: Run, given: Supplied) -> tuple[object, ...]:
        return (
            label,
            _answer(at.rate(pump.pump, given)),
            _answer(at.rate(sodium_return.back, given)),
        )

    return _table(
        ("supplied state", "pump", "return"),
        row("ATP 8 amol", two_seconds, {}),
        row("ATP 4 amol", two_seconds, {atp: 4 * amol}),
        row("ATP 8 amol, capacity zero", no_capacity, {}),
    )


def _pump_effects() -> str:
    from cellmodel import amol
    from examples.ch13_physics.run import model, pump

    return _table(
        ("4 amol of accepted pump cycles", "changes"),
        *(
            (fact, f"{change.value:+} {change.unit}")
            for fact, change in model.effects(pump.pump, 4 * amol).items()
        ),
    )


def _speed() -> str:
    from examples.ch14_motion.run import heavy_load, light_load, transport

    return _table(
        ("run", "velocity from the force balance"),
        *((at.label, _answer(at.solve(transport.velocity))) for at in (light_load, heavy_load)),
    )


def _chances() -> str:
    from examples.ch09_histories.capture import captured_by, won_by

    one, two = ("r1",), ("r1", "r2")
    return _table(
        ("question", "one receptor", "two receptors"),
        ("place filled by 1 T", captured_by(1, one), captured_by(1, two)),
        ("place filled by 3 T", captured_by(3, one), captured_by(3, two)),
        ("r1 holds the place", won_by("r1", one), won_by("r1", two)),
        ("r2 holds the place", "", won_by("r2", two)),
    )


def _weights() -> str:
    from cellmodel import each
    from examples.ch09_histories.rates import one_receptor, two_receptors, x, y, z

    half = 0.5 * each
    rows: list[tuple[object, ...]] = [("supplied weights", "load", "x′", "y′", "z′", "sum")]
    for label, given in (
        ("the start: 1, 0, 0", {}),
        ("½, ½, 0", {x: half, y: half, z: 0 * each}),
    ):
        for at in (one_receptor, two_receptors):
            rates = [at.rate_of_change(v, given) for v in (x, y, z)]
            assert all(isinstance(r, Known) for r in rates)
            total = sum((r.value for r in rates if isinstance(r, Known)), 0 * each / T)
            rows.append((label, at.label.split()[1], *(_answer(r) for r in rates), plain(total)))
    return _table(*rows)


def _calcium() -> str:
    from cellmodel import U, plain
    from examples.ch18_time.run import C_, P, R, S_, rate_one, rate_two

    rows: list[tuple[object, ...]] = [
        ("reported row", "C from its balance", "S from its balance", "reported C", "reported S", "agrees")
    ]
    for label, at, pumped, returned, c, s in (
        ("v = 1, time 1", rate_one, 1, 1, 8, 2),
        ("v = 1, time 3", rate_one, 3, 3, 8, 2),
        ("v = 2, time 1", rate_two, 2, 1.213, 7.213, 2.787),
        ("v = 2, time 3", rate_two, 6, 4.446, 6.446, 3.554),
        ("v = 2, time 3, as submitted", rate_two, 6, 4.446, 5.554, 4.446),
    ):
        transfers = {P: pumped * U, R: returned * U}
        residuals = at.residuals({**transfers, C_: c * U, S_: s * U})
        rows.append(
            (
                label,
                _answer(at.solve(C_, transfers)),
                _answer(at.solve(S_, transfers)),
                plain(c * U),
                plain(s * U),
                "yes" if all(r.value == 0 for r in residuals.values()) else "no",
            )
        )
    return _table(*rows)


def _calcium_rates() -> str:
    from examples.ch18_time.run import P, R, back, edited, pump, rate_one, rate_two, unphosphorylated

    return _table(
        ("description", "history", "pump", "return"),
        *(
            ("transfers", at.label.split(", ")[1], _answer(at.rate(pump.pump)), _answer(at.rate(back.back)))
            for at in (unphosphorylated, edited)
        ),
        *(
            ("relations", at.label.split(", ")[1], _answer(at.rate_of_change(P)), _answer(at.rate_of_change(R)))
            for at in (rate_one, rate_two)
        ),
    )


def _relations_pump() -> str:
    from cellmodel import amol
    from examples.ch19_foundations.pump import pump, two_seconds

    later = {pump.X: 4 * amol, pump.Y: 2 * amol}
    stated = {pump.X: (8 - 1.85222) * amol, pump.Y: 4 * amol}
    return _table(
        ("supplied X and Y", "A", "N", "K", "outside Na", "dX/dt"),
        *(
            (
                label,
                _answer(two_seconds.solve(pump.A, given)),
                _answer(two_seconds.solve(pump.N, given)),
                _answer(two_seconds.solve(pump.K, given)),
                _answer(two_seconds.value(pump.outside_sodium, given)),
                _answer(two_seconds.rate_of_change(pump.X, given), places),
            )
            for label, given, places in (
                ("the start: 0 and 0", {}, 0),
                ("4 and 2 amol", later, 0),
                ("8 − 1.85222 and 4 amol", stated, 5),
            )
        ),
    )


def _several() -> str:
    from examples.ch19_foundations.several import (
        a,
        b,
        both_one,
        two_authors,
        with_equal,
        with_product,
    )

    return _listed(
        *(
            (at.label, (("a + b", at.solve(a + b)), ("a", at.solve(a))))
            for at in (two_authors, with_equal, both_one, with_product)
        )
    )


OUTPUTS: dict[str, Callable[[], str]] = {
    "ch17_marker/output/tie.txt": _tie,
    "ch17_marker/output/lost.txt": _lost,
    "ch07_functions/output/rates.txt": _rates,
    "ch07_functions/output/two_controls.txt": _two_controls,
    "ch09_histories/output/chances.txt": _chances,
    "ch09_histories/output/weights.txt": _weights,
    "ch10_sharing/output/no_policy.txt": _no_policy,
    "ch10_sharing/output/grants.txt": _grants,
    "ch13_physics/output/charge.txt": _charge,
    "ch13_physics/output/rates.txt": _pump_rates,
    "ch13_physics/output/effects.txt": _pump_effects,
    "ch14_motion/output/speed.txt": _speed,
    "ch18_time/output/rates.txt": _calcium_rates,
    "ch18_time/output/balances.txt": _calcium,
    "ch19_foundations/output/pump.txt": _relations_pump,
    "ch19_foundations/output/several.txt": _several,
}


def write() -> None:
    for name, produce in OUTPUTS.items():
        path = HERE / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(produce())
        print(f"wrote examples/{name}")


if __name__ == "__main__":
    write()
