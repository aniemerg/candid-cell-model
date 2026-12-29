"""Cytosolic mevalonate entry with farnesyl diphosphate feedback.

Vary FPP at fixed R-mevalonate and ATP. Compare formation of substrate
for PMVK and delivery of IPP to GGPS1. FPP can both constrain upstream
supply and act as a downstream starter. One ATP transfers its terminal
phosphate to each retained C6 molecule. Exclude peroxisomal enzyme.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_dolichol import fpp
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_pmvk import substrate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MevalonateEntry(Component):
    source = (
        "Q03426 RHEA:17065. PMID 18302342 mammalian kinase feedback "
        "supports competition with ATP. Use annotated human ATP Km "
        "178 micromolar at local 100 micromolar/U matching PMVK. "
        "Keep 74 micromolar from PMID 9325256 as an alternative. "
        "Assume 1 U effective FPP inhibition scale without sequestration, "
        "1 U mevalonate midpoint and 1/T maximum per site. Mg buffered."
    )
    enzyme: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    km_atp = parameter(1.78 * U, within=(0.001 * U, 1000 * U))
    _capacity = turnover * enzyme * acid / (1 * U + acid)
    _km = km_atp * (1 + inhibitor / (1 * U))
    phosphorylate = cycle(rate=_capacity * atp / (_km + atp),
                          per_cycle=[move(1, acid, product), move(1, atp, adp)],
                          publish_extent=True)


active = cell.stock(cytosol, "active_mvk", U)
mevalonate = cell.stock(cytosol, "r_mevalonate", U)
reaction = MevalonateEntry(enzyme=active, acid=mevalonate, product=substrate,
                           atp=atp_c, adp=adp_c, inhibitor=fpp)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.05 * U / T, source="Assume unit active cytosolic cohort at steady delivery."),
    degradation(active, 0.05 / T, source="Borrow PMVK illustrative 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, mevalonate: 0 * U}
