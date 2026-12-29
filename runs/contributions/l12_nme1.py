"""P15531 GO:0004550, PMC4601533 mammalian endocytosis and
reconstitution assays link NM23-H1/H2 to local GTP supply for dynamin.
Treat an NME1-containing fraction of the existing active NDPK pool as
recruitable. DAB2 occupancy reports pit availability, not direct binding.
Local GTP rapidly mixes with the free pool. No dynamin-specific flux inferred.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, proportional, reads_amount, share
from runs.contributions.l02_glycan import kinase
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l11_dab2 import pit
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class PitRecharge(Component):
    source = (
        "Assume capture at half the pit release scale at unit opportunity, "
        "absorbing unknown NME1 abundance. While recruited, favor GDP over "
        "bulk UDP and dADP. Match AK9 forward kinetics and allow proportional "
        "access up to twice a GDP pool per T. Omit histidyl intermediate."
    )
    mobile: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(acceptor, capacity=ceiling * acceptor, grant=proportional)
    allocation = share(mobile, capacity=ceiling * mobile, grant=proportional)
    capture = parameter(0.15 / (U * T), nonnegative=True)
    release = parameter(0.3 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    dock = flow(source=mobile, target=local, rate=capture * mobile * sites)
    return_free = flow(source=local, target=mobile, rate=release * local)
    recharge = cycle(rate=activity * local * acceptor * donor,
                     per_cycle=[move(1, donor, spent), move(1, acceptor, product)],
                     publish_extent=True)


local = cell.stock(cytosol, "pit_nme1_ndpk", U)
route = PitRecharge(mobile=kinase, sites=pit, local=local, acceptor=gdp, product=gtp,
                    donor=atp_c, spent=adp_c)
supply = synthesis(kinase, 0.05 * U / T, source="Assume assembly balances 1 U mobile NDPK.")
loss = degradation(kinase, 0.05 / T, source="Assume mobile lifetime 20 T and protection at pits.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {local: 0 * U}
