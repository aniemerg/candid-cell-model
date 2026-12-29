"""Reactome R-HSA-9969875, canonical R2TP cohort. PMID 31817850
supports asymmetric nucleotide occupancy. PMID 34492227 disputes a
direct PIH1D1 exchange role. Use spontaneous effective exchange at
one accessible ring site with the other five unresolved. No attribution
to a specific exchange factor or concerted six-site ATP cleavage.

Represent the pre-existing l12_ruvbl ring as ADP-loaded. Follow a
single ATP-loaded excursion, assuming HSP90 loading and ring separation
wait during the excursion. Compare l02_r2tp_hsp90 tether occupancy at
matched ring input and different ATP levels. Add loaded to total R2TP
and count one bound nucleotide in each state. At steady occupancy one
free ADP and Pi arise per ATP consumed. Water and protons implicit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_ruvbl import complexed
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class R2TPExchange(Component):
    source = __doc__
    resting: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    # doi:10.3390/biom10040605 reports 0.132 Pi/min per protomer
    # for coexpressed RUVBL1/2. Use the six-protomer scale as a
    # synthetic turnover assuming 1 T = 1 min here. Exchange at unit
    # ATP matches 0.5/T ring separation. Neither is measured in R2TP.
    exchange = parameter(0.5 / (U * T), nonnegative=True)
    activity = parameter((6 * 0.132) / T, nonnegative=True)
    bind = cycle(rate=exchange * resting * atp,
                 per_cycle=[move(1, resting, loaded), spend(1, atp), form(1, adp)], publish_extent=True)
    reset = cycle(rate=activity * loaded, per_cycle=[move(1, loaded, resting), form(1, pi)],
                  publish_extent=True)


loaded = cell.stock(cytosol, "r2tp_single_ring_exchange_site_atp", U)
parts: tuple[Component, ...] = (
    R2TPExchange(resting=complexed, loaded=loaded, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {loaded: 0 * U}
