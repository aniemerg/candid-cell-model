"""Resolve MAR06622 with human diphosphate specificity. ATP favors
a pyrimidine-selective state of existing cytosolic RNR. Compare DUT
supply against dADP formation and glycan UDP recycling. One reduced
thioredoxin per dUDP. Each net dUTP costs one ATP to ADP. Assume rapid
nuclear equilibration of dUTP as for l01_cdadc1, no UTP reduction.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l01_cdadc1 import dutp
from runs.contributions.l02_glycan import kinase, udp
from runs.contributions.l02_rrm1 import datp, inactive
from runs.contributions.l05_txnrd1 import rnr, reduced, oxidized
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_ndpk_dt import NdpKinaseReturn
from runs.contributions.l10_pyruvate import dgtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class PyrimidineSelection(Component):
    source = (
        "P23921 UniProt specificity annotation by similarity. Assume "
        "nondepleting effectors, 1 U ATP and dGTP response scales, "
        "1/T selection and basal return. Restrict to low CDP, low dTTP. "
        "CDP reduction by these same sites is in l10_rnr_cdp_glrx, on the "
        "glutaredoxin branch of R-HSA-111742 rather than this thioredoxin "
        "one, so the low-CDP restriction applies to this cycle only. "
        "Share dATP-inhibited state and 1/(U T) inhibition of l02_rrm1. "
        "Match dilute ADP reduction at unit substrates. Buffer water."
    )
    purine: Stock = reads_amount(U)
    pyrimidine: Stock = reads_amount(U)
    off: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    datp: Stock = reads_amount(U)
    dgtp: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    dithiol: Stock = reads_amount(U)
    disulfide: Stock = reads_amount(U)
    switch = parameter(1 / T, nonnegative=True)
    inhibit = parameter(1 / (U * T), nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    _selection = switch / (1 * U + atp + dgtp)
    recruit = flow(source=purine, target=pyrimidine, rate=_selection * purine * atp)
    return_sites = flow(source=pyrimidine, target=purine,
                        rate=_selection * pyrimidine * (1 * U + dgtp))
    suppress = flow(source=pyrimidine, target=off, rate=inhibit * pyrimidine * datp)
    reduce = cycle(rate=activity * pyrimidine * substrate * dithiol,
                   per_cycle=[move(1, substrate, product), move(1, dithiol, disulfide)],
                   publish_extent=True)


sites = cell.stock(cytosol, "pyrimidine_selective_rnr", U)
dudp = cell.stock(cytosol, "dudp", U)
parts: tuple[Component, ...] = (
    PyrimidineSelection(purine=rnr, pyrimidine=sites, off=inactive, atp=atp_c, datp=datp,
                        dgtp=dgtp, substrate=udp, product=dudp, dithiol=reduced, disulfide=oxidized),
    NdpKinaseReturn(mobile=kinase, donor=atp_c, spent=adp_c, acceptor=dudp,
                    product=dutp).named("ndpk_charge_dudp"),
    NdpKinaseReturn(mobile=kinase, donor=dutp, spent=dudp, acceptor=adp_c,
                    product=atp_c).named("ndpk_return_dutp"),
    Access(pool=sites).named("pyrimidine_rnr_access"),
    Access(pool=dutp).named("nuclear_dutp_access"),
    degradation(sites, 0.1 / T, source="Same active loss as l05_txnrd1, supply via switching only."),
)
start: dict[Stock, Quantity] = {sites: 0 * U, dudp: 0 * U}
