"""Conditional ER DHEA sulfate input in a compatible steroidogenic cell.

Compare NADH production and androstenedione with sulfatase activity off.
Count one steroid in substrate, free DHEA or product. Sulfate released
equals hydrolysis extent. Keep sulfate in the lumen and assume rapid
membrane passage of free DHEA to the accessible HSD3B2 pool.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l11_hsd3b2 import enzyme as hsd3b2, SteroidConversion
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class SterylSulfatase(Component):
    source = (
        "P08842 RHEA:19873. PMID 23466819 human STS DHEA-S assay, "
        "UniProt apparent Km 24.8 micromolar and mass-specific Vmax "
        "354.4 micromol/min/mg. Active mass unknown. Set illustrative "
        "lumenal midpoint 1 U and turnover 1/T so unit enzyme at 1 U "
        "substrate matches the unit HSD3B2 hazard. Assume mature "
        "Ca-loaded enzyme, buffered water and protons."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    sulfate: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    hydrolyze = cycle(rate=turnover * enzyme * substrate / (substrate + 1 * U),
                      per_cycle=[move(1, substrate, alcohol), form(1, sulfate)], publish_extent=True)


enzyme = cell.stock(cytosol, "er_active_sts", U)
substrate = cell.stock(cytosol, "er_luminal_dhea_sulfate", U)
sulfate = cell.stock(cytosol, "er_luminal_sulfate", U)
alcohol = cell.stock(cytosol, "dhea", U)
product = cell.stock(cytosol, "androstenedione", U)
route = SterylSulfatase(enzyme=enzyme, substrate=substrate, alcohol=alcohol, sulfate=sulfate)
# UniProt P26439 supports the C19 route. In the dilute pulse assume
# independent unsaturated access with the same synthetic scale as C21.
conversion = SteroidConversion(active=hsd3b2, precursor=alcohol, product=product,
                               oxidized=nad, reduced=nadh).named("hsd3b2_dhea")
supply = synthesis(enzyme, 0.05 * U / T, source="Effective delivery after SUMF1 maturation.")
loss = degradation(enzyme, 0.05 / T, source="Borrow HSD3B2 synthetic 20 T lifetime.")
parts: tuple[Component, ...] = (route, conversion, supply, loss)
start: dict[Stock, Quantity] = {enzyme: 1 * U, substrate: 0 * U, sulfate: 0 * U, alcohol: 0 * U, product: 0 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=enzyme).named("bl_l11_sts_enzyme_access"),
)


from runs.protein_lifetimes import lifetime as measured_lifetime

life_sts = measured_lifetime("STS", enzyme)
parts = life_sts.renew(parts)
start.update(life_sts.start)
