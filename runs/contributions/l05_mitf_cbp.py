"""R-HSA-9824977, Price et al. 1998 and PMID 31123060.
l05_mitf_exit already resolves ERK2 transfer to S73. Model the
proposed increase in coactivator recruitment specifically on the
primed PMEL footprint. No additional S73 reaction and no obligatory
lysine chemistry from binding. Equal access for CREBBP and EP300
and twice basal output while occupied are illustrative assumptions.

Compare PMEL RNA and S69 export at fixed ERK2 with different free
CREBBP. Count each recruited writer with the corresponding free pool
and each complex as one site with one primed MITF-M dimer.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l05_mitf as m, l05_mitf_exit as priming
from runs.contributions.l05_foxd3 import PaxOutput
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


cbp = cell.stock(nucleus, "pmel_mitf_p73_crebbp", U)
ep = cell.stock(nucleus, "pmel_mitf_p73_ep300", U)
parts: tuple[Component, ...] = (
    Access(pool=priming.first).named("pmel_p73_access"),
    *(rule for factor, site, label in ((m.crebbp, cbp, "crebbp"), (m.p300, ep, "ep300")) for rule in (
        m.PmelBinding(factor=factor, vacant=priming.first, bound=site).named("pmel_p73_" + label),
        PaxOutput(site=site, active=m.ac.productive, opened=m.ac.opened, closed=m.ac.closed,
                  actb=m.tx.actb_available, aldh2=m.tx.aldh2_available, rna=m.rna).named("pmel_tx_" + label),
    )),
)
start: dict[Stock, Quantity] = {cbp: 0 * U, ep: 0 * U}
