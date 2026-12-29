"""R-HSA-5690759. PMID 19815555 supports HCF-1N association and
editing by BAP1 in human cell assays. Track a processed pair carrying
one effective ubiquitin package on its N subunit. Assume HCF-1 can
access BAP1 in the free ASXL1 complex and only edited free HCF-1
can join the modeled TFB1M and TFB2M promoter complexes. No inference
of HCF-1 destruction. Compare histone editing as BAP1 is occupied.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l03_hcfc1 import hcf
from runs.contributions.l07_mbd6 import prdub
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.nuclear_inventory import cell, nucleus


class HcfCleavage(Component):
    source = (
        "Assume one complex per HCF-1, 1 T capture at unit partner, "
        "0.5/T escape and 1/T complete editing as for UCHL3 at 1 U. "
        "Lump product release with cleavage, water buffered."
    )
    bound: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    detached: Stock = reads_amount(U)
    activity = parameter(1 / T, nonnegative=True)
    release = cycle(rate=activity * bound,
                    per_cycle=[move(1, bound, product), form(1, enzyme), form(1, detached)],
                    publish_extent=True)


marked, held, detached = (cell.stock(nucleus, key, U) for key in (
    "ub_processed_hcfc1", "bap1_asxl1_ub_hcfc1", "hcfc1_detached_ub_packages"))
parts: tuple[Component, ...] = (
    InhibitorBinding(inhibitor=prdub, partner=marked, bound=held).named("bap1_capture_hcfc1"),
    Access(pool=held).named("bap1_hcfc1_access"),
    HcfCleavage(bound=held, enzyme=prdub, product=hcf, detached=detached),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (marked, held, detached)}
