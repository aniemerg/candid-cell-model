"""Complete cardiac troponin for the existing ACTC1 decoration routes.

P19429, PMIDs 11735257 and 10806205, doi:10.1038/nature01780
human cardiac core structure. Represent one TNNC1, one TNNI3 and
one TNNT2 per unit. Select a C-I intermediate as an illustrative
assembly order. Structural ion loading implicit. The exchangeable
regulatory calcium site is tracked after incorporation by CardiacGate.

Substitute free subunits for preassembled troponin at matched potential
supply. Vary TNNI3 to compare ACTC1 incorporation and TPM1 use. Count
one I and C in intermediate, trimer and each newly decorated unit,
including PAK3-modified states. Count T only from trimer onward.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_actc1 import troponin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TroponinAssembly(Component):
    source = (
        "Assume closed subunit inputs, unit encounter times of 1 T, "
        "2 T intermediate residence and 2/T sharing before commitment. "
        "Treat completed complexes as stable until decoration."
    )
    calcium_sensor: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    anchor: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(pair, capacity=limit * pair, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=capture * calcium_sensor * inhibitor,
                 per_cycle=[move(1, inhibitor, pair), spend(1, calcium_sensor)])
    separate = cycle(rate=release * pair,
                     per_cycle=[move(1, pair, inhibitor), form(1, calcium_sensor)])
    assemble = cycle(rate=capture * pair * anchor,
                     per_cycle=[move(1, pair, trimer), spend(1, anchor)], publish_extent=True)


c, i, t, pair = (
    cell.stock(cytosol, name, U) for name in (
        "free_cardiac_tnnc1", "free_tnni3", "free_tnnt2", "cardiac_tnnc1_tnni3",
    )
)
parts: tuple[Component, ...] = (
    TroponinAssembly(calcium_sensor=c, inhibitor=i, anchor=t, pair=pair, trimer=troponin),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (c, i, t, pair)}
