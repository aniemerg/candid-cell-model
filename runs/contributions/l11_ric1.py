"""Optional Rab6A-marked Golgi carrier pulse.

Supply GDP-Rab6 and compare generic BICD2 delivery with recruitment off.
Each carrier retains its Rab6 through delivery. Only the recruited stage
holds GEF. Each exchange swaps one bound GDP for GTP. Loaded sequesters
one assembled dynein-dynactin-BICD2 unit until release after transit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_dynactin import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class RicRecruitment(Component):
    source = (
        "R-HSA-6811428 and PMC3516758 human RIC1-RGP1 Rab6A exchange. "
        "PMID 16473624 supports Bicaudal-D linkage to dynein-dynactin. "
        "Assume a TGN site with one recruitable Rab6A, one GEF complex "
        "and rapid carrier budding upon motor engagement. Retain active Rab6 "
        "during a single journey. Borrow BICD2 one ATP equivalent per "
        "cargo and 1 T unit-input transit, use this scale for docking "
        "and exchange and cap competing access at two such hazards."
    )
    gef: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    exchange = parameter(1 / (U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    movement = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    gef_access = share(gef, capacity=ceiling * gef, grant=proportional)
    motor_access = share(motor, capacity=ceiling * motor, grant=proportional)
    dock = cycle(rate=binding * resting * gef,
                 per_cycle=[move(1, resting, recruited), spend(1, gef)])
    activate = cycle(rate=exchange * recruited * gtp,
                     per_cycle=[move(1, recruited, mobile), form(1, gef), move(1, gtp, gdp)],
                     publish_extent=True)
    engage = cycle(rate=capture * mobile * motor,
                   per_cycle=[move(1, mobile, loaded), spend(1, motor)])
    transport = cycle(rate=movement * loaded * atp,
                      per_cycle=[move(1, loaded, delivered), form(1, motor),
                                 move(1, atp, adp), form(1, pi)], publish_extent=True)


gef = cell.stock(cytosol, "tgn_ric1_rgp1", U)
resting, recruited, mobile, loaded, delivered = (
    cell.stock(cytosol, "rab6a_" + state, U)
    for state in ("gdp", "gdp_ric1_rgp1", "gtp_tgn_carrier", "gtp_bicd2_motor", "gtp_delivered")
)
route = RicRecruitment(gef=gef, resting=resting, recruited=recruited, mobile=mobile,
                       motor=active, loaded=loaded, delivered=delivered, gtp=gtp, gdp=gdp,
                       atp=atp_c, adp=adp_c, pi=phosphate_c)
supply = synthesis(gef, 0.1 * U / T, source="Effective TGN assembly balanced at unit free GEF.")
loss = degradation(gef, 0.1 / T, source="Assume 10 T free lifetime, protection on binding.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {
    gef: 1 * U, resting: 0 * U, recruited: 0 * U, mobile: 0 * U, loaded: 0 * U, delivered: 0 * U,
}
