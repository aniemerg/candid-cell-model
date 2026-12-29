"""R-HSA-203946. Include Q15119 as an additional kinase based
on PMID 11486000 single-site recombinant human E1 measurements
in phosphate buffer. Select site 1 then 2, leaving site 3 to PDK1.
PMID 15491150 reports ATP Km increasing from 5 to 39 micromolar
with E2 and slow ADP release. Model the E2-associated population.
U has no assigned matrix molarity, so use only qualitative inhibition.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_pdk4 import pdc, phosphorylated, substrate
from runs.contributions.l03_pdk4_second import double
from runs.contributions.l10_exchange import atp_m, adp_m
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class PdkTwo(Component):
    source = (
        "Rank twice PDK4 at site 1 and half at site 2 before "
        "product inhibition. Assume low ATP occupancy and double "
        "the effective ADP penalty at 1 U pyruvate. Ignore transient "
        "sequestration of these ligands and buffer Mg and protons."
    )
    kinase: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pyr: Stock = reads_amount(U)
    rate = parameter(0.2 / (U * U * T), nonnegative=True)
    transfer = cycle(
        rate=rate * kinase * target * atp * (1 * U * U) /
             (1 * U * U + adp * (1 * U + pyr)),
        per_cycle=[move(1, target, marked), move(1, atp, adp)], publish_extent=True,
    )


active = cell.stock(matrix, "pdc_bound_pdk2", U)
parts: tuple[Component, ...] = (
    PdkTwo(kinase=active, target=pdc, marked=phosphorylated, atp=atp_m,
           adp=adp_m, pyr=substrate).named("pdk2_site_one"),
    PdkTwo(kinase=active, target=phosphorylated, marked=double, atp=atp_m,
           adp=adp_m, pyr=substrate, rate=0.025 / (U * U * T)).named("pdk2_site_two"),
    degradation(active, 0.05 / T, source="Borrow PDK3 pulse lifetime of 20 T."),
)
# Vary pyruvate at fixed initial ADP and PDK2. More pyruvate both
# feeds E1 and attenuates its inhibition. Each mark consumes one ATP
# and preserves one E1 equivalent until the shared phosphatases act.
start: dict[Stock, Quantity] = {active: 0 * U}
