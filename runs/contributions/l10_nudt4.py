"""Follow cytosolic 5-InsP7 hydrolysis and ATP-dependent regeneration.

NUDT4 feeds the common phosphate pool and returns InsP6 to IP6K1.
The isolated pair conserves inositol. Include downstream IP8 forms in
the expanded balance and exclude the distinct l11_nudt3 PP-InsP4 cohort.
Buffer metal ions, water and protons.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_nudt3 import product as ip5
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
    competitor: Stock = reads_amount(U)
    turnover = parameter(0.05 / T, nonnegative=True)
    half = parameter(0.1 * U, within=(0.001, 1000))
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    # Saiardi et al. 2000 J Biol Chem 275:24686 (PMID 10827188), mammalian
    # type 1 kinase: InsP6 Km 6.7 micromolar and InsP5 Km 1.2 micromolar,
    # competing substrates. Measured. At the 0.1 micromolar per U scale of
    # l12_ip6k2 these are 67 U and 12 U. l10_ip6k1_ip5 carries the InsP5
    # reaction with the same occupancy term.
    km_six = parameter(67 * U, within=(0.001, 1000))
    km_five = parameter(12 * U, within=(0.001, 1000))
    release = cycle(
        rate=turnover * phosphatase * ip7 / (ip7 + half),
        per_cycle=[move(1, ip7, ip6), form(1, pi)], publish_extent=True,
    )
    restore = cycle(
        rate=activity * kinase * ip6 * atp / (1 + ip6 / km_six + competitor / km_five),
        per_cycle=[move(1, ip6, ip7), move(1, atp, adp)], publish_extent=True,
    )


nudt4 = cell.stock(cytosol, "active_nudt4", U)
ip6k1 = cell.stock(cytosol, "active_ip6k1", U)
ip7 = cell.stock(cytosol, "inositol_5_diphosphate_pentakisphosphate", U)
ip6 = cell.stock(cytosol, "inositol_hexakisphosphate", U)
reaction = InositolPyrophosphateCycle(
    phosphatase=nudt4, kinase=ip6k1, ip7=ip7, ip6=ip6, atp=atp_c, adp=adp_c, pi=phosphate_c,
    competitor=ip5,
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


# NUDT4 (UniProt Q9NZJ9, RHEA:22384) supplies the cytosol pool read by
# InositolPyrophosphateCycle.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth_nudt4 = expression_sources.replace_supply(
    parts, "NUDT4", nudt4, route="rapid", existing_message=True,
)
parts = expression_birth_nudt4.parts
start.update(expression_birth_nudt4.start)


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=nudt4).named("bl_l10_nudt4_nudt4_access"),
)
