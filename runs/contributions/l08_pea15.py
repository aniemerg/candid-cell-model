"""Q15121. doi:10.1038/ncomms2687 structures support binding
to both ERK2 forms and restriction of nuclear localization. Use
unmodified PEA15 in a cytosolic pulse. Approximate bound kinase
as inaccessible to MEK, DUSP7 and other clients until release.
Keep ERK2 phosphorylation unchanged throughout occupancy.

At matched total ERK2 vary available PEA15. Compare DUSP1
stabilization and nuclear import. Count both complexes in PEA15
and ERK2 totals, two phosphates only in the doubly marked complex.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l10_dusp7 import active, erk2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CytosolicRetention(Component):
    source = (
        "Use approximate 50 nM affinity (PMC5547609 ref 41) at assumed "
        "1 micromolar/U locally. Apply equally to both states. Choose "
        "0.5/T release as half a unit nuclear import hazard and set "
        "capture accordingly. Hold scaffold stable during the pulse."
    )
    anchor: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    off = parameter(0.5 / T, nonnegative=True)
    kd = parameter(0.05 * U, within=(0.001, 1000))
    _capture = off * anchor / kd
    bind = cycle(rate=_capture * plain, per_cycle=[move(1, plain, held), spend(1, anchor)])
    trap = cycle(rate=_capture * marked,
                 per_cycle=[move(1, marked, protected), spend(1, anchor)], publish_extent=True)
    unbind = cycle(rate=off * held, per_cycle=[move(1, held, plain), form(1, anchor)])
    release = cycle(rate=off * protected,
                    per_cycle=[move(1, protected, marked), form(1, anchor)], publish_extent=True)


anchor, held, protected = states = tuple(
    cell.stock(cytosol, name, U) for name in ("pea15", "pea15_erk2", "pea15_diphospho_erk2")
)
parts: tuple[Component, ...] = (
    CytosolicRetention(anchor=anchor, plain=erk2, marked=active, held=held, protected=protected),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
