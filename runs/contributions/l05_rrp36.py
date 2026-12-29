"""Q96EU6, PMID 20038530. Human RRP36 contributes to early
pre-rRNA processing. Select a subset of newly captured precursors
that requires recruitment before entering the pre-A1 pool. This
ordering relative to UTP20 is illustrative. No direct cleavage by
RRP36 is implied. Keep the existing A1 flux and spacer accounting.

Move 0.25 U of available processome sets into incomplete, with
equal Pol I supply. Compare UTP20 recruitment and post-A1 RNA
as free RRP36 varies. Count one precursor and set while waiting,
then retain one RRP36 allotment per completed reusable set.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, reads_amount, spend
from runs.contributions import l06_utp20 as u
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class EarlyRecruitment(Component):
    source = "Borrow UTP20 capture 2/(U T) and recruitment 4/(U T) for the preceding step."
    precursor: Stock = reads_amount(U)
    incomplete: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    capture = cycle(rate=u.assembly.association * precursor * incomplete,
                    per_cycle=[move(1, incomplete, waiting), spend(1, precursor)])
    recruit = cycle(rate=u.assembly.recruitment * waiting * factor,
                    per_cycle=[move(1, waiting, ready), spend(1, factor)], publish_extent=True)


incomplete, waiting, free = (cell.stock(nucleus, name, U) for name in (
    "ssu_sets_lacking_rrp36_utp20", "precursor_waiting_for_rrp36", "available_rrp36",
))
parts: tuple[Component, ...] = (
    EarlyRecruitment(precursor=u.l07_sl1.pre_rrna, incomplete=incomplete, waiting=waiting,
                     factor=free, ready=u.waiting),
    Access(pool=free).named("rrp36_access"),
    synthesis(free, 0 * U / T, source="Optional nuclear RRP36 supply."),
    degradation(free, 0.1 / T, source="Assume UTP14A-like 10 T free lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (incomplete, waiting, free)}
