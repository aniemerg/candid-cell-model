"""PMID 37551430, mammalian ORCA/Orc2 and modified nucleosome
structures and H4K20me3 chromatin recruitment. Resolve a supplied
G1 cohort of marked sites requiring LRWD1 delivery. Replace equal
vacant origin weight. Assume one reader per site, recruitment via
the resident ORC2 and reader return on stable ORC engagement.
Later ORC dissociation returns a generally accessible slot, so
the distinction applies to initial recruitment only.

Compare the existing CDC6-dependent loading and free ATP-bound
ORC at fixed marked origin input with varying nuclear LRWD1.
Count bound in reader and site inventories, including all common
occupied, GRWD1-bound, vacant and licensed sites in the latter.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l05_orc4 as o
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class MarkedRecruitment(Component):
    source = "Borrow ORC4 1 T recruitment at unit partner and 2 T reader residence."
    site: Stock = reads_amount(U)
    reader: Stock = reads_amount(U)
    orc: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=capture * site * orc,
                 per_cycle=[move(1, site, occupied), spend(1, orc), form(1, reader)],
                 publish_extent=True)


free, marked, bound = (cell.stock(nucleus, key, U) for key in (
    "free_lrwd1", "h4k20me3_initial_origins", "lrwd1_h4k20me3_origins",
))
parts: tuple[Component, ...] = (
    Access(pool=o.assembled, ceiling=3 / T).named("atp_orc_access"),
    Access(pool=bound).named("lrwd1_site_access"),
    CapPartner(cap=marked, partner=free, occupied=bound, association=1 / (U * T)).named("lrwd1_mark"),
    MarkedRecruitment(site=bound, reader=free, orc=o.assembled, occupied=o.occupied),
)
start: dict[Stock, Quantity] = {free: 0 * U, marked: 0 * U, bound: 0 * U}
