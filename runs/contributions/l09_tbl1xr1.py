"""Q9BZK7. PMID 18193033 supports mutual recruitment of
TBL1-TBLR1 and beta-catenin at Wnt target promoters. Restrict to a
conditional TCF7L2-bound site outside the existing NKD2 and MITF
loci. Compare available beta-catenin for CHD8-regulated NKD2 and
KDM2A tagging. Stop at promoter occupancy. Hepatocyte totals and
half-lives (PMIDs 35579278, 29449567) do not set promoter-competent
complexes or residence in T.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_kdm2a import client
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_pias4_sumo import tcf
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.nuclear_inventory import cell, nucleus


class TcfOccupancy(InhibitorBinding):
    source = (
        "Assume one unmodified TCF7L2 per accessible site, reversible "
        "1/(U T) capture and 2 T residence outside TNIK access."
    )


class TblRecruitment(Component):
    source = (
        "One functional TBL1X-TBL1XR1 set and one nuclear CTNNB1 "
        "per TCF site. Assume concerted binding on the same 1 T "
        "unit-input scale and joint release before TCF exchange."
    )
    site: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    recruit = cycle(rate=association * site * beta * adaptor,
                    per_cycle=[move(1, site, held), spend(1, beta), spend(1, adaptor)])
    detach = cycle(rate=release * held,
                   per_cycle=[move(1, held, site), form(1, beta), form(1, adaptor)])


vacant, site, adaptor, held = states = tuple(
    cell.stock(nucleus, name, U) for name in (
        "tbl_wnt_site", "tbl_wnt_tcf7l2", "available_tbl1x_tbl1xr1", "tbl_wnt_tcf7l2_ctnnb1_tbl",
    )
)
parts: tuple[Component, ...] = (
    TcfOccupancy(inhibitor=vacant, partner=tcf, bound=site),
    # TCF7L2 here and TCF7L1 in l04_tcf7l1_wnt draw on the same vacant sites.
    Access(pool=vacant).named("tbl_wnt_vacant_access"),
    Access(pool=site).named("tbl_wnt_tcf_access"),
    TblRecruitment(site=site, beta=client, adaptor=adaptor, held=held),
    # The Wnt site and the ABCB4 PPARA site in l04_abcb4_ppara draw on one adaptor pool.
    Access(pool=adaptor).named("tbl1x_tbl1xr1_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
