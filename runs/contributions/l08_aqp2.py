"""P41181 RHEA:29667. Optional collecting duct AQP2 reserve.
PMID 11076974 oocyte localization study motivates three Ser256
phosphorylations per delivered homotetramer. Treat that threshold
as an effective commitment step, not a universal requirement.

Compare cell water and LRRC8A:D response at fixed osmole imbalance
with differing AVPR2 input through shared Gs, cAMP and PKA. Count
four pores per internal tetramer and surface pores individually.
Both sides together conserve water. ATP phosphorylation and reset
move three phosphates per tetramer. Ignore renewal over the pulse.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l12_aqp8 as water
from runs.contributions.l03_pkig import active as pka
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Aqp2Traffic(Component):
    source = (
        "Assume sequential PKA marks with 1/T per transfer at unit "
        "PKA and ATP. Pool them into a threefold slower insertion. "
        "Assume 2 T surface residence, rapid buffered phosphatase "
        "reset on retrieval, and permissive Mg and protons."
    )
    reserve: Stock = reads_amount(U)
    pores: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    delivery = parameter((1 / 3) / (U * U * T), nonnegative=True)
    retrieval = parameter(0.5 / T, nonnegative=True)
    insert = cycle(rate=delivery * kinase * reserve * donor,
                   per_cycle=[spend(1, reserve), form(4, pores), move(3, donor, spent)],
                   publish_extent=True)
    return_to_reserve = cycle(rate=retrieval * pores / 4,
                              per_cycle=[spend(4, pores), form(1, reserve), form(3, pi)],
                              publish_extent=True)


reserve = cell.stock(cytosol, "internal_aqp2_tetramers", U)
pores = cell.stock(cytosol, "apical_aqp2_pores", U)
traffic = Aqp2Traffic(reserve=reserve, pores=pores, kinase=pka, donor=atp_c, spent=adp_c, pi=phosphate_c)
# Borrow AQP8 mobility per pore. Water allocation already in l08_aqp1.
exchange = water.WaterExchange(
    channels=pores, na_i=water.sodium_in, na_o=water.sodium_out,
    k_i=water.potassium_in, k_o=water.potassium_out, cl_i=water.chloride_in,
    cl_o=water.chloride_out, inside=water.inside, outside=water.outside,
).named("apical_aqp2_water")
parts: tuple[Component, ...] = (traffic, exchange)
start: dict[Stock, Quantity] = {reserve: 0 * U, pores: 0 * U}
