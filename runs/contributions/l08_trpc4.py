"""Q9UBN4 RHEA:29671. PMC4743816, receptor-operated TRPC4
in HEK293 cells requires Gi/o and PLC delta1. Assume active
Gi2 can gate the channel while retaining beta-gamma in the
rearranged heterotrimer. Resolve Na and Ca entry independently
under fixed inward drive. Omit voltage, K flux and other TRPCs.

Compare RGS17 at identical Gi2 activation, small priming calcium
and finite bath. Entering Ca supports PLC delta1 cleavage and IP3
production. Na enters the shared pump pool. Each ion moves between
two existing stocks, with no additional phosphoinositide cleavage.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l05_bdkrb2 import pip2
from runs.contributions.l08_gnai2 import active as gi2
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.contributions.l10_plcd1 import active as plcd1
from runs.contributions.l11_pkd1l3 import bath
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ReceptorOperatedEntry(Component):
    source = (
        "Assume rapid activation by Gi2 and substrate-engaged PLC. "
        "Use PLC delta1 calcium midpoint and substrate dependence "
        "as occupancy proxies before resource limits. Assume unit "
        "midpoints and 0.5/T ion transfer at unit fully open channels. "
        "No inference of selectivity from the arbitrary amount scales."
    )
    channels: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    plc: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    ci: Stock = reads_amount(U)
    co: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    permeability = parameter(0.5 / (U * T), nonnegative=True)
    _engaged = plc * ci / (1 * U + ci) * lipid / (1 * U)
    _open = channels * signal / (1 * U + signal) * _engaged / (1 * U + _engaged)
    ca = flow(source=co, target=ci, rate=permeability * _open * co, publish_total=True)
    na = flow(source=no, target=ni, rate=permeability * _open * no, publish_total=True)


active = cell.stock(cytosol, "surface_trpc4_tetramer", U)
route = ReceptorOperatedEntry(channels=active, signal=gi2, plc=plcd1, lipid=pip2,
                              ci=calcium, co=bath, ni=sodium_in, no=sodium_out)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional preassembled channel cohort."),
    degradation(active, 0.1 / T, source="Borrow PLC delta1 10 T residence."),
    # Loss here and retrieval to the spectrin reserve in l12b_trpc4_sptan1
    # both draw on surface channels.
    Access(pool=active).named("surface_trpc4_access"),
)
start: dict[Stock, Quantity] = {active: 0 * U}
