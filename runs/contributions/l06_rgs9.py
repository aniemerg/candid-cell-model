"""Vary R9AP during a matched rod pulse. Compare cGMP loss and RGS7
assembly. Preserve one GNB5 per complex and count double PDE6 twice
for transducin. Each extra reset returns one GDP trimer and one Pi.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_gnb5 import folded, cct
from runs.contributions.l05_gnat1 import cilium, free, single, double, trimer, phosphate_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class RodGap(Component):
    source = (
        "O75916 RGS9-1. PMID 11495924 and 12560335. Restrict acceleration "
        "to PDE6-bound GNAT1 and R9AP-anchored GAP. Borrow RGS6 CCT handoff "
        "as a proxy for a GNB5 pool competent for the retinal long isoform. "
        "Assume prompt ciliary delivery upon docking, one anchor per pair. "
        "Unit encounters and 1 T release, one extra basal reset per site "
        "at 1 U GAP. Use rod PDE6 buffered water and rapid trimer return."
    )
    beta: Stock = reads_amount(U)
    cage: Stock = reads_amount(U)
    regulator: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    anchor: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    one: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    capture = cycle(rate=encounter * regulator * beta,
                    per_cycle=[move(1, beta, held), spend(1, regulator)])
    deliver = cycle(rate=release * held, per_cycle=[move(1, held, pair), form(1, cage)])
    dock = cycle(rate=encounter * anchor * pair,
                 per_cycle=[move(1, pair, gap), spend(1, anchor)], publish_extent=True)
    reduce = cycle(rate=2 * activity * gap * two,
                   per_cycle=[move(1, two, one), form(1, resting), form(1, pi)], publish_extent=True)
    reset = cycle(rate=activity * gap * one,
                  per_cycle=[move(1, one, empty), form(1, resting), form(1, pi)], publish_extent=True)


regulator, held, pair = (cell.stock(cytosol, name, U) for name in (
    "rgs9_1", "rgs9_1_gnb5_cct", "rgs9_1_gnb5",
))
anchor = cell.stock(cilium, "rgs9bp", U)
gap = cell.stock(cilium, "rgs9_1_gnb5_rgs9bp", U)
parts: tuple[Component, ...] = (
    RodGap(beta=folded, cage=cct, regulator=regulator, held=held, pair=pair, anchor=anchor,
           gap=gap, one=single, two=double, empty=free, resting=trimer, pi=phosphate_c),
    Access(pool=double).named("rod_pde6_double_access"),
    degradation(gap, 0.05 / T, source="Borrow RGS6 20 T lifetime for intact complex loss."),
)
# Optional closed regulator and anchor pulses. Assembly supplies active GAP.
start: dict[Stock, Quantity] = {s: 0 * U for s in (regulator, held, pair, anchor, gap)}
