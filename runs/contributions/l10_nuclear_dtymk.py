"""MAR06613. Supply positive entry only for a nuclear DTYMK scenario.
At fixed total sites compare dATP available to primase and dTDP
available to NDPK. Each transfer preserves one thymidylate and one
deoxyadenylate. Assume rapid pore exchange of nucleotides. No second
site supply, with renewal and retirement only in cytosol.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_dctd import dtdp, dtymk
from runs.contributions.l01_mthfr import dtmp
from runs.contributions.l02_rrm1 import datp
from runs.contributions.l05_txnrd1 import dadp
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_dtymk_return import ReverseThymidylateKinase
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.nuclear_inventory import cell, nucleus


class DtymkPartition(Component):
    source = (
        "P23919 nuclear annotation and MAR06613 motivate conditional "
        "partition. No known active nuclear fraction from total copies. "
        "Assume reversible entry and 1 T mean nuclear residence."
    )
    free: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    entry = parameter(0 / T, nonnegative=True)
    exit_rate = parameter(1 / T, nonnegative=True)
    enter = flow(source=free, target=local, rate=entry * free)
    leave = flow(source=local, target=free, rate=exit_rate * local)


class NuclearThymidylateTransfer(ReverseThymidylateKinase):
    source = (
        "PMID 2538159 human placental enzyme accepts dATP as well as "
        "ATP. P23919 prefers ATP. Assume dilute alternate donor half "
        "as effective at equal amounts, 0.5/(U² T), equal reverse "
        "coefficient and buffered Mg. Keep ATP route on local sites."
    )


sites = cell.stock(nucleus, "active_dtymk", U)

parts: tuple[Component, ...] = (
    DtymkPartition(free=dtymk, local=sites),
    Access(pool=dtymk).named("dtymk_partition_access"),
    *(NuclearThymidylateTransfer(sites=sites, donor=a, released=b, acceptor=c, product=d,
                                 activity=k / (U * U * T)).named("nuclear_dtymk_" + name)
      for name, a, b, c, d, k in (
          ("atp", atp_c, adp_c, dtmp, dtdp, 1),
          ("adp", dtdp, dtmp, adp_c, atp_c, 1),
          ("datp", datp, dadp, dtmp, dtdp, 0.5),
          ("dadp", dtdp, dtmp, dadp, datp, 0.5),
      )),
)
start: dict[Stock, Quantity] = {sites: 0 * U}
