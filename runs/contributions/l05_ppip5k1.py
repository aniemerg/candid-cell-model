"""MAR07656. Recombinant human PPIP5K1 PMID 17702752 Km
0.34 micromolar PP-InsP5. Assume 1 micromolar/U for IP7.
PMID 28126903 supports phosphate inhibition of hydrolysis without
direct phosphate stimulation of this kinase. Borrow PPIP5K2 1 U
phosphate midpoint and match forward rate at unit substrates.
Use a conditional PPIP5K1 pulse and the existing XPR1 response.
A completed cycle hydrolyzes one ATP, retaining the inositol ring.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l06_ppip5k2 import ip7, ip8, atp_c, adp_c, phosphate_c
from runs.contributions.l09_turnover import Access


class InositolPhosphateCycle(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    ip7: Stock = reads_amount(U)
    ip8: Stock = reads_amount(U)
    atp_c: Stock = reads_amount(U)
    adp_c: Stock = reads_amount(U)
    phosphate_c: Stock = reads_amount(U)
    activity = parameter(1.34 / (U * T), nonnegative=True)
    half = parameter(0.34 * U, within=(0.001, 1000))
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    charge = cycle(rate=activity * active * atp_c * ip7 / (half + ip7),
                   per_cycle=[spend(1, ip7), spend(1, atp_c), form(1, ip8), form(1, adp_c)],
                   publish_extent=True)
    discharge = cycle(rate=hydrolysis * active * ip8 * (1 * U) / (1 * U + phosphate_c),
                      per_cycle=[spend(1, ip8), form(1, ip7), form(1, phosphate_c)],
                      publish_extent=True)


active = cell.stock(cytosol, "active_ppip5k1", U)
reaction = InositolPhosphateCycle(
    active=active,
    ip7=ip7,
    ip8=ip8,
    atp_c=atp_c,
    adp_c=adp_c,
    phosphate_c=phosphate_c,
)
parts: tuple[Component, ...] = (reaction, Access(pool=ip8).named("cytosolic_ip8_access"), *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0 * U / T, source="Optional PPIP5K1 supply."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 0 * U,
}


# PPIP5K1 (UniProt Q6PFW1, RHEA:37459) supplies the cytosol pool read by
# InositolPhosphateCycle.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "PPIP5K1", active, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
