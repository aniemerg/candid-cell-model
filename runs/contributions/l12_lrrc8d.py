"""Q7L1W4 GO:0005225. Reduced volume-dependent chloride permeability.

Use the resolved 4:2 LRRC8A:D hexamer from doi:10.1038/s41467-025-67052-5
Fig 1, one possible stoichiometry. Assume a single concerted assembly step
and ignore lipid occupancy. Compare removal of D at fixed initial A in a
swollen cell. Count A + 4 pores and D + 2 pores against supply and loss.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions import l12_aqp8 as water
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SwellingResponse(Component):
    source = (
        "Assume pairing of available subunit batches and a steep graded "
        "volume gate with midpoint 20% above the AQP8 6 U reference. "
        "Choose Hill exponent 8 to resolve that change. At reference "
        "volumes borrow BEST1 permeability scale within a factor of two. "
        "With negligible voltage, net chloride movement follows the sign "
        "of the concentration difference and feeds back on AQP8 and NCC."
    )
    a: Stock = reads_amount(U)
    d: Stock = reads_amount(U)
    pores: Stock = reads_amount(U)
    wi: Stock = reads_amount(U)
    wo: Stock = reads_amount(U)
    ci: Stock = reads_amount(U)
    co: Stock = reads_amount(U)
    association = parameter(0.5 / (U * T), nonnegative=True)
    midpoint = parameter(7.2 * U, within=(0.1, 100))
    mobility = parameter(0.025 / (U * U * T), nonnegative=True)
    assemble = cycle(rate=association * (a / 4) * (d / 2),
                     per_cycle=[spend(4, a), spend(2, d), form(1, pores)])
    _v4 = wi * wi * wi * wi
    _h4 = midpoint * midpoint * midpoint * midpoint
    _conductance = mobility * pores * _v4 * _v4 / (_v4 * _v4 + _h4 * _h4)
    release = flow(source=ci, target=co, rate=_conductance * ci * wo, publish_total=True)
    entry = flow(source=co, target=ci, rate=_conductance * co * wi, publish_total=True)


a = cell.stock(cytosol, "lrrc8a_subunits", U)
d = cell.stock(cytosol, "lrrc8d_subunits", U)
pores = cell.stock(cytosol, "surface_lrrc8a4d2", U)
response = SwellingResponse(a=a, d=d, pores=pores, wi=water.inside, wo=water.outside,
                            ci=water.chloride_in, co=water.chloride_out)
parts: tuple[Component, ...] = (
    response,
    synthesis(a, 0.4 * U / T, source="Assume A for 0.1 U pores per T."),
    synthesis(d, 0.2 * U / T, source="Assume matching D supply."),
    degradation(pores, 0.1 / T, source="Borrow 10 T residence from AQP8."),
)
start: dict[Stock, Quantity] = {a: 4 * U, d: 2 * U, pores: 0 * U}
