"""Q9Y295 RHEA:19669. Cytosolic DRG1 GTP hydrolysis.

PMID 23711155 Table 1, purified human DRG1, potassium-permissive
GTPase assay. Km 0.25 mM GTP and kcat 0.147 per min, corresponding
to 3.59 nmol/min/mg. Use the reported turnover once. Assume locally
1 U GTP represents 1 mM and 1 T maps to a minute for this comparison.
Do not infer an in-cell temperature correction from the 42 C optimum.
PMID 29915238 supports retaining catalytic function after hydroxylation.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_jmjd7 import client, modified
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DrgTurnover(Component):
    source = (
        "Assume both DRG1 forms are equally active in the existing closed "
        "pulse. PMID 23711155 reports fourfold stimulation by Lerepo4 "
        "(DFRP1) without affinity change. Use rapid equilibrium and an "
        "illustrative 1 U half-effect for a buffered free DFRP1 input. "
        "Hold K and Mg permissive, omit GDP inhibition in the early pulse "
        "and buffer protons and water."
    )
    native: Stock = reads_amount(U)
    hydroxy: Stock = reads_amount(U)
    dfrp1: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(0.147 / T, nonnegative=True)
    km = parameter(0.25 * U, within=(0.001, 100))
    _effective = (native + hydroxy) * (1 + 3 * dfrp1 / (1 * U + dfrp1))
    hydrolysis = cycle(rate=turnover * _effective * donor / (km + donor),
                       per_cycle=[move(1, donor, product), form(1, pi)], publish_extent=True)


dfrp1 = cell.stock(cytosol, "available_zc3h15", U)
reaction = DrgTurnover(native=client, hydroxy=modified, dfrp1=dfrp1, donor=gtp, product=gdp, pi=phosphate_c)
parts: tuple[Component, ...] = (reaction,)
# Compare eIF2B and GDP-mannose supply at equal GTP with varying DFRP1.
# DRG1 total is unchanged and each hydrolysis delivers one GDP and Pi.
start: dict[Stock, Quantity] = {dfrp1: 0 * U}
