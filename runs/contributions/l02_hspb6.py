"""O14558. Can human HSPB6 shift free HSPB1 availability for ACTB?

PMID 27717639 native MS supports heterodimeric building blocks in
mixed oligomers. Resolve one HSPB6 homodimer in exchange with free
subunits, then count mixed units without fixing oligomer size. In
this limiting case only free HSPB1 enters the actin buffer and MK5
reaction. No claim that mixed oligomers lack chaperone activity.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_bgn import ProteoglycanRetention
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_mk5 import site
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HSPB6Exchange(Component):
    source = "Assume reversible homodimerization at the ACTB encounter and release scales."
    free: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    pair = cycle(rate=binding * free * free, per_cycle=[spend(2, free), form(1, dimer)])
    split = cycle(rate=release * dimer, per_cycle=[spend(1, dimer), form(2, free)])


class MixedSmallHSP(ProteoglycanRetention):
    source = "Assume fourfold longer residence than homodimer to represent preference."


free, dimer, mixed = states = tuple(cell.stock(cytosol, name, U) for name in (
    "free_hspb6", "hspb6_homodimer", "hspb1_hspb6_units",
))
parts: tuple[Component, ...] = (
    Access(pool=free).named("hspb6_access"),
    HSPB6Exchange(free=free, dimer=dimer),
    MixedSmallHSP(core=free, partner=site, bound=mixed, off=0.25 / T),
    synthesis(free, 0 * U / T, source="Conditional cytosolic HSPB6 supply."),
    degradation(free, 0.1 / T, source="Assume 10 T free lifetime as for MK5."),
)
# Compare ACTB release and SIRT2-G6PD activity across dimer pulses.
# Add mixed to HSPB1. HSPB6 = free + 2*dimer + mixed before turnover.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
