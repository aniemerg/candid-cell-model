"""PMID 8940107, mammalian splicing reporters. Model the
SFSWAP-sensitive contribution to exon 4 skipping on the existing
PTPRC cohort. The same SFSWAP favors the distal 5' site in its
own second intron while SF2 favors the proximal site. Track the
two nuclear products without assuming either coding potential.

Use unit-factor capture and resolution times of 1 T as for
hnRNP L. Assume one factor per commitment and return it on exon
resolution. At fixed PTPRC vary a supplied SFSWAP precursor for
exon 4 export and SRSF1 remaining for ACTB. Count both SWAP-bound
precursors in the protein total and each in its own RNA balance.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l04_hnrnpll as ptprc
from runs.contributions.l04_nsrp1 import V5Commitment, ready
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


free, pre, distal, proximal, own, sf2, other = states = tuple(
    cell.stock(nucleus, name, U) for name in (
        "free_sfswap", "sfswap_intron2", "sfswap_distal", "sfswap_proximal",
        "sfswap_self_bound", "sfswap_srsf1", "ptprc_sfswap",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=free).named("sfswap_access"),
    Access(pool=pre).named("sfswap_intron2_access"),
    V5Commitment(precursor=pre, factor=free, occupied=own, product=distal).named("sfswap_distal"),
    V5Commitment(precursor=pre, factor=ready, occupied=sf2, product=proximal).named("sfswap_proximal"),
    V5Commitment(precursor=ptprc.precursor, factor=free, occupied=other,
                 product=ptprc.skipped).named("sfswap_ptprc"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
