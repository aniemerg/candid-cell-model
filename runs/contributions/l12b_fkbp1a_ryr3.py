"""FKBP12 occupies ready RyR3 tetramers and steadies their closed state.

UPB-P62942-Q15413 (UniProtKB 2026_04, P62942 SUBUNIT). PMID 10358090
(Murayama 1999, RyR3 immunopurified from rabbit diaphragm): the purified
channel carried no FKBP12 yet kept the ability to bind it. PMID 22100703
(Wen 2012, recombinant pulldown and NMR): FKBP12 binds RyR1, RyR3 and
IP3R1 through its hydrophobic FK506 pocket, the peptidyl-prolyl isomerase
site, so a channel-bound copy is not a free isomerase. PMID 14970260
(Van Acker 2004, RyR3 stably expressed in HEK293): a valine to aspartate
change that impairs FKBP12 binding gave global release at about 20-fold
lower caffeine, about 1.5-fold more sparking cells and unchanged maximal
releasable calcium. Overexpressed FKBP12 lowered sparking only with the
binding-competent receptor.

Reconcile locations: cytosolic FKBP12 meets the cytosolic face of the SR
channel. Consequence modeled: occupied tetramers need more calcium to
open, with the same maximal opening and discharge, and each holds four
FKBP12 copies away from the proline exchange of l02_fkbp1a.

The half-response in l01_ryr3 now describes FKBP12-free tetramers. With
FKBP12 at its default 1 U most ready RyR3 becomes occupied, so that
comparison shifts toward less RyR3 amplification. Set association to
0/(U T) to recover it. The two U scales are independent nominal choices:
FKBP12 far exceeds RyR3 in cells (1.3e5 copies per primary hepatocyte,
PMID 35579278, a cell with little RyR3), so use RyR3 pulses well below
1 U when the question is gating and not FKBP12 depletion.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l01_ryr3 import CalciumTrigger, ready
from runs.contributions.l02_fkbp1a import enzyme
from runs.contributions.l10_serca import stored
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CalstabinOccupancy(Component):
    source = (
        "Four FKBP12 per tetramer, one per chain, borrowed from RyR1. "
        "Occupy and vacate a tetramer in one concerted step. Partial "
        "occupancy is not resolved. Assumed: capture 0.5/(U T) per "
        "tetramer and 20 T mean residence, giving about ten occupied per "
        "free tetramer at 1 U FKBP12. No affinity is reported in the cited "
        "abstracts. Only ready tetramers exchange. Copies on open or spent "
        "tetramers stay held through the single pulse of l01_ryr3."
    )
    bare: Stock = reads_amount(U)
    fkbp: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    association = parameter(0.5 / (U * T), nonnegative=True)
    dissociation = parameter(0.05 / T, nonnegative=True)
    # Occupied tetramers leave by release here and by gating below.
    ceiling = parameter(4 / T, nonnegative=True)
    access = share(held, capacity=ceiling * held, grant=proportional)
    bind = cycle(
        rate=association * bare * fkbp,
        per_cycle=[spend(1, bare), spend(4, fkbp), form(1, held)],
        publish_extent=True,
    )
    release = cycle(
        rate=dissociation * held,
        per_cycle=[spend(1, held), form(1, bare), form(4, fkbp)],
    )


held, held_open, held_spent = (
    cell.stock(cytosol, "sr_ryr3_fkbp12_" + name, U) for name in ("ready", "open", "spent")
)
occupancy = CalstabinOccupancy(bare=ready, fkbp=enzyme, held=held).named(
    "l12b_fkbp1a_ryr3_occupancy")
# Same trigger, store and maximal opening as the free channel (maximal
# release unchanged, measured). The 2 U half-response is four times the
# free value: direction measured with caffeine, size assumed. The 20-fold
# caffeine shift is not transferred to calcium.
steadied = CalciumTrigger(
    ready=held, opened=held_open, spent=held_spent, ca=calcium, lumen=stored, half=2 * U,
).named("l12b_fkbp1a_ryr3_route")
parts: tuple[Component, ...] = (occupancy, steadied)
# Compare free calcium and FKBP12-catalyzed delivery after equal RyR3 pulses
# with association on or off. FKBP12 total is free plus four per occupied
# ready, open or spent tetramer. No occupied RyR3 until both are present.
start: dict[Stock, Quantity] = {held: 0 * U, held_open: 0 * U, held_spent: 0 * U}
