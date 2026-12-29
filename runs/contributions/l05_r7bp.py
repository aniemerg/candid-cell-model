"""P49802. Orlandi et al. 2012, GPR158/179 regulate G protein
signaling, report mutually exclusive R7BP and GPR158 contacts
with RGS7. PMID 26895961 supports R7BP-dependent membrane
targeting. Use mature membrane R7BP and l02_gnb5 released dimer.

At fixed folded GNB5, RGS7 and GPR158 vary R7BP. Compare
glycine-sensitive GNAO1 reset with total Pi release. One
RGS7:GNB5 per docked anchor. Count occupied and available
anchor together. No second RGS7 or G protein supply.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_gnb5 import dimer
from runs.contributions.l06_gpr158 import active, resting, phosphate_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MembraneRgsSeven(Component):
    source = (
        "Assume GPR158-like encounter and unliganded GAP "
        "coefficients. Use a reversible 2 T R7BP residence. "
        "No glycine site on this complex. Equal catalytic "
        "efficiency is a comparison assumption. Buffer water."
    )
    partner: Stock = reads_amount(U)
    anchor: Stock = reads_amount(U)
    complex_: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    reset: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    docking = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    gap = parameter(1 / (U * T), nonnegative=True)
    recruit = cycle(rate=docking * partner * anchor,
                    per_cycle=[move(1, partner, complex_), spend(1, anchor)])
    release = cycle(rate=off * complex_, per_cycle=[move(1, complex_, partner), form(1, anchor)])
    hydrolyze = cycle(rate=gap * complex_ * loaded,
                      per_cycle=[move(1, loaded, reset), form(1, pi)], publish_extent=True)


anchor = cell.stock(cytosol, "membrane_r7bp", U)
bound = cell.stock(cytosol, "r7bp_rgs7_gnb5", U)
parts: tuple[Component, ...] = (
    MembraneRgsSeven(partner=dimer, anchor=anchor, complex_=bound, loaded=active, reset=resting, pi=phosphate_c),
    Access(pool=dimer).named("rgs7_gnb5_anchor_choice"),
    Access(pool=anchor).named("r7bp_access"),
    synthesis(anchor, 0 * U / T, source="Optional membrane R7BP input."),
    degradation(anchor, 0.05 / T, source="Borrow free PDCL residence, protect occupied anchor."),
)
start: dict[Stock, Quantity] = {anchor: 0 * U, bound: 0 * U}
