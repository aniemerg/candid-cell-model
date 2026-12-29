"""Follow cytosolic 5-InsP7 hydrolysis and ATP-dependent regeneration.

NUDT4 feeds the common phosphate pool and returns InsP6 to IP6K1.
The sum of these inositol species is constant. This pulse excludes the
distinct PP-InsP4 cohort in l11_nudt3, alternative isomers and further
pyrophosphorylation. Buffer metal ions, water and protons.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class InositolPyrophosphateCycle(Component):
    source = (
        "R03 Q9NZJ9 IDA 726829 and 726840, GO:0052845 IEA 726834. "
        "PMID 24021644 reports saturable 5-InsP7 hydrolysis with lower "
        "DIPP2 turnover than DIPP1, Km range across the panel 35–148 nM. "
        "Assume 0.1 U half saturation without mapping U to nM, 0.05/T "
        "turnover for pooled DIPP2 isoforms. Human IP6K1 UniProt Q92551 "
        "by similarity. Assume 2 T return at unit ATP and kinase."
    )
    phosphatase: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    ip7: Stock = reads_amount(U)
    ip6: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(0.05 / T, nonnegative=True)
    half = parameter(0.1 * U, within=(0.001, 1000))
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    release = cycle(
        rate=turnover * phosphatase * ip7 / (ip7 + half),
        per_cycle=[move(1, ip7, ip6), form(1, pi)], publish_extent=True,
    )
    restore = cycle(
        rate=activity * kinase * ip6 * atp,
        per_cycle=[move(1, ip6, ip7), move(1, atp, adp)], publish_extent=True,
    )


nudt4 = cell.stock(cytosol, "active_nudt4", U)
ip6k1 = cell.stock(cytosol, "active_ip6k1", U)
ip7 = cell.stock(cytosol, "inositol_5_diphosphate_pentakisphosphate", U)
ip6 = cell.stock(cytosol, "inositol_hexakisphosphate", U)
reaction = InositolPyrophosphateCycle(
    phosphatase=nudt4, kinase=ip6k1, ip7=ip7, ip6=ip6, atp=atp_c, adp=adp_c, pi=phosphate_c,
)
parts: tuple[Component, ...] = (
    reaction,
    *(part for enzyme in (nudt4, ip6k1) for part in (
        synthesis(enzyme, 0.1 * U / T, source="Assume mature supply balances loss at unit amount."),
        degradation(enzyme, 0.1 / T, source="Borrow illustrative 10 T lifetime from DIPP1."),
    )),
)
# Synthetic fully pyrophosphorylated cohort initially at the assumed half-saturation.
start: dict[Stock, Quantity] = {nudt4: 1 * U, ip6k1: 1 * U, ip7: 0.1 * U, ip6: 0 * U}
