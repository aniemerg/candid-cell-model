"""Supply lumen-facing PE instead of preloading the BLTP3B donor.

Compare Golgi PE arrival with and without competing lumenal PS.
Sum lumenal PE, accessible endosomal PE and Golgi PE. Track PS on both
leaflets separately. Total flip extent equals ATP loss from this route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l06_bltp3b import endosome
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class EndosomeFlip(Component):
    source = (
        "Q9Y2G3 PMID 30018401 ATP11B-CDC50A aminophospholipid activity. "
        "Reported ATP Km 730 micromolar, Vmax 9.5 micromol/min/mg. "
        "Assume local ATP 1 millimolar/U for 0.73 U midpoint, 1/T "
        "maximum per transporter, equal PS and PE accessibility at "
        "1 U half levels as in ATP11A. One ATP per flipped lipid, "
        "water and protons buffered. Assign the BLTP3B tracer pool "
        "to the accessible cytosolic leaflet."
    )
    active: Stock = reads_amount(U)
    pe: Stock = reads_amount(U)
    ps: Stock = reads_amount(U)
    exposed_pe: Stock = reads_amount(U)
    exposed_ps: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _flux = turnover * active * atp / (atp + 0.73 * U) / (pe + ps + 1 * U)
    flip_pe = cycle(rate=_flux * pe,
                    per_cycle=[move(1, pe, exposed_pe), move(1, atp, adp), form(1, pi)],
                    publish_extent=True)
    flip_ps = cycle(rate=_flux * ps,
                    per_cycle=[move(1, ps, exposed_ps), move(1, atp, adp), form(1, pi)],
                    publish_extent=True)


active = cell.stock(cytosol, "endosomal_atp11b_cdc50a", U)
pe = cell.stock(cytosol, "endosomal_lumenal_pe", U)
ps = cell.stock(cytosol, "endosomal_lumenal_ps", U)
exposed_ps = cell.stock(cytosol, "endosomal_cytosolic_ps", U)
route = EndosomeFlip(active=active, pe=pe, ps=ps, exposed_pe=endosome, exposed_ps=exposed_ps,
                     atp=atp_c, adp=adp_c, pi=phosphate_c)
supply = synthesis(active, 0.1 * U / T, source="Effective assembly balanced at unit transporter.")
loss = degradation(active, 0.1 / T, source="Borrow ATP11A 10 T lifetime.")
parts: tuple[Component, ...] = (
    route, supply, loss,
    # ATP11B, ATP8A2, ATP9A and both ATP8A1 pairs (l08_atp8a1 and
    # l11b_atp8a1_cdc50b) all flip from this lumenal pool. It carried no
    # allocation policy, so those simultaneous draws were unbounded.
    Access(pool=ps).named("endosomal_lumenal_ps_access"),
)
start: dict[Stock, Quantity] = {active: 1 * U, pe: 0 * U, ps: 0 * U, exposed_ps: 0 * U}
