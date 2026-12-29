"""Compare ER and cytosolic peroxide sinks after an ERO1B pulse.

Vary AQP11 and follow PDIA1 oxidation, PRDX1 demand and LRRC8D response
to cytosolic swelling. Treat inside water as cytosolic, adding 1 U
lumenal water to the conserved bath + cytosol total. Ignore the volume
contribution of water formed in chemical reactions.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions import l12_aqp8 as water
from runs.contributions.l02_ero1b import peroxide
from runs.contributions.l05_catalase import cytosolic
from runs.expression_inventory import cytosol
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ERPermeation(Component):
    source = (
        "Q8NBQ7 RHEA:29667 PMID 24918044 water, PMID 31546170 human "
        "AQP11 peroxide flux across ER. Assume independent passive "
        "exchange, one U buffered ER osmoles and the AQP8 Na/K/Cl "
        "proxy outside ER. Cross multiply concentration differences by "
        "both volumes, matching AQP8 variable mobility. Use illustrative "
        "1 T relaxation for each at 7 U total and unit pores. Share "
        "ER peroxide with PRDX4 above two pools/T."
    )
    pores: Stock = reads_amount(U)
    cyt_water: Stock = reads_amount(U)
    er_water: Stock = reads_amount(U)
    cyt_peroxide: Stock = reads_amount(U)
    er_peroxide: Stock = reads_amount(U)
    na: Stock = reads_amount(U)
    k: Stock = reads_amount(U)
    cl: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(er_peroxide, capacity=limit * er_peroxide, grant=proportional)
    mobility = parameter((1 / 7) / (U * U * T), nonnegative=True)
    permeability = parameter((1 / 7) / (U * U * T), nonnegative=True)
    osmoles = parameter(1 * U, nonnegative=True)
    water_in = flow(source=cyt_water, target=er_water,
                    rate=mobility * pores * cyt_water * osmoles)
    water_out = flow(source=er_water, target=cyt_water,
                     rate=mobility * pores * er_water * (na + k + cl))
    peroxide_in = flow(source=cyt_peroxide, target=er_peroxide,
                       rate=permeability * pores * cyt_peroxide * er_water, publish_total=True)
    peroxide_out = flow(source=er_peroxide, target=cyt_peroxide,
                        rate=permeability * pores * er_peroxide * cyt_water, publish_total=True)


active = cell.stock(cytosol, "er_active_aqp11_pores", U)
lumen = cell.stock(cytosol, "er_luminal_water", U)
route = ERPermeation(pores=active, cyt_water=water.inside, er_water=lumen, cyt_peroxide=cytosolic,
                     er_peroxide=peroxide, na=water.sodium_in, k=water.potassium_in, cl=water.chloride_in)
supply = synthesis(active, 0 * U / T, source="Optional ER pore pulse.")
loss = degradation(active, 0.1 / T, source="Borrow AQP8 10 T mean lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 0 * U, lumen: 1 * U}
