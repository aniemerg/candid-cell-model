"""Compare a 1 U internal AQP5 pulse with surface delivery disabled.

Follow LRRC8 activity at matched ionic imbalance. Use the shared bath
as apical lumen only. Count one pore per monomer in intact tetramers.
Water stays conserved across the two volumes. Retain the l08_aqp1
reference range to avoid biased relaxation from separate access caps.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions import l12_aqp8 as water
from runs.contributions.l01_cardiac import calcium
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ApicalRecruitment(Component):
    source = (
        "P55064 RHEA:29667 PMID 12801959. Rat parotid study "
        "PII S0006291X98983954 reported apical recruitment within 1 min "
        "and reversal beyond 5 min. Extrapolate optional calcium-responsive "
        "trafficking to a human cohort. Assume delivery 1/T at saturation, "
        "1 U calcium midpoint, retrieval 0.2/T after a transient signal, "
        "no minutes-to-T map. Share reserve with loss above 2/T and "
        "borrow AQP8 pore mobility. No transepithelial prediction."
    )
    reserve: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    cue: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(reserve, capacity=ceiling * reserve, grant=proportional)
    delivery = parameter(1 / T, nonnegative=True)
    retrieval = parameter(0.2 / T, nonnegative=True)
    expose = flow(source=reserve, target=surface,
                  rate=delivery * reserve * cue / (1 * U + cue), publish_total=True)
    recover = flow(source=surface, target=reserve, rate=retrieval * surface)


reserve = cell.stock(cytosol, "internal_aqp5_pores", U)
surface = cell.stock(cytosol, "apical_aqp5_pores", U)
traffic = ApicalRecruitment(reserve=reserve, surface=surface, cue=calcium)
exchange = water.WaterExchange(
    channels=surface, na_i=water.sodium_in, na_o=water.sodium_out, k_i=water.potassium_in,
    k_o=water.potassium_out, cl_i=water.chloride_in, cl_o=water.chloride_out,
    inside=water.inside, outside=water.outside,
).named("aqp5_water")
supply = synthesis(reserve, 0 * U / T, source="Optional glandular pore cohort.")
loss = degradation(reserve, 0.1 / T, source="Assume 10 T residence internally, exposed pores protected.")
parts: tuple[Component, ...] = (traffic, exchange, supply, loss)
start: dict[Stock, Quantity] = {reserve: 0 * U, surface: 0 * U}
