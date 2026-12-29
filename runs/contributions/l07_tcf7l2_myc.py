"""Resolve a Wnt-responsive MYC cohort within the existing TBL sites.

Q9NQB0 PMID 19966299 supports a beta-catenin/TCF-dependent 5'-3'
enhancer contact in human cell lines. PMID 18193033 supports mutual
TBL and beta-catenin recruitment to Wnt targets. Test TCF7L2 with
TBL at both ends as an explicit hypothesis in intestinal cells.
Assign the optional TBL sites to paired MYC enhancer ends only in
this scenario. Require two occupied ends per productive locus. Treat
the preexisting MYC slot as a transcription allocation shared with
ESR1, without claiming overlap between DNA recognition elements.

At 0.002 U available ends and 0.001 U MYC slots vary free TCF7L2
or SOX17. Follow MYC templates, HuR occupancy and translation. One
contact holds two each of TCF7L2, CTNNB1, TBL sets and Wnt sites
plus one MYC slot. Return both assembled ends on loop dissolution.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import transcription as tx
from runs.contributions.l09_tbl1xr1 import held
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_ncoa5 import MycOutput, vacant, message
from runs.nuclear_inventory import cell, nucleus


class MycLoop(Component):
    source = (
        "Assume equally populated ends in a matched cohort. Use half "
        "the total for each end and borrow TBL 1/(U² T) encounter "
        "and 2 T residence. This is an effective contact rate only."
    )
    ends: Stock = reads_amount(U)
    slot: Stock = reads_amount(U)
    loop: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    join = cycle(rate=capture * (0.5 * ends) * (0.5 * ends) * slot,
                 per_cycle=[spend(2, ends), move(1, slot, loop)])
    separate = cycle(rate=off * loop, per_cycle=[form(2, ends), move(1, loop, slot)])


loop = cell.stock(nucleus, "myc_tcf7l2_wnt_loop", U)
parts: tuple[Component, ...] = (
    MycLoop(ends=held, slot=vacant, loop=loop),
    Access(pool=held).named("tbl_recruited_access"),
    Access(pool=vacant).named("myc_slot_access"),
    MycOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
              available=loop, message=message).named("wnt_myc_output"),
)
start: dict[Stock, Quantity] = {loop: 0 * U}
