"""Compete SNX32 with ATG9A sorters for free SNX4.

At fixed TFRC uptake compare ERC arrival and mobile ATG9A. Selected
holds one SNX4/32 pair and TFRC-apo unit. Iron was released upstream.
Use the Rab15 sorting allocation and the existing EHD4 team.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_ehd4 import team, returning1, waiting, atp_c, adp_c, phosphate_c
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_snx4 import four
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NexinPair(SkaPairing):
    source = (
        "Q86XE0 PMID 37158588 SNX32-SNX4 BAR association and "
        "PX-dependent TFRC recognition. Assume 1:1 encounters at "
        "1/(U T) and 0.5/T escape, permissive membrane lipids."
    )


class SortingHandoff(Component):
    source = (
        "PMID 18331452 EHD4-dependent early endosome exit. Assume "
        "SNX32-selected TFRC uses the shared local teams without "
        "requiring direct interaction. Borrow the EHD4 1 T unit "
        "transfer and one effective ATP hydrolysis per carrier. "
        "Free cargo can still use basal EHD4 sorting."
    )
    motor: Stock = reads_amount(U)
    selected: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    rate = parameter(1 / (U * U * T), nonnegative=True)
    handoff = cycle(rate=rate * motor * selected * atp,
                    per_cycle=[move(1, selected, delivered), form(1, pair), move(1, atp, adp), form(1, pi)],
                    publish_extent=True)


free, pair, selected = states = tuple(cell.stock(cytosol, name, U) for name in (
    "free_snx32", "snx4_snx32", "snx4_snx32_tfrc_apo"))
parts: tuple[Component, ...] = (
    # The SNX4 pairing here and the ESCPE-1 pairing of l11b_snx1_snx32 both
    # draw on free SNX32, with different destinations for the same molecule.
    Access(pool=free).named("free_snx32_access"),
    Access(pool=pair).named("snx32_pair_access"),
    # SNX4 here and SNX2 in l11_snx2_snx32 both pair with free SNX32.
    Access(pool=free).named("free_snx32_access"),
    Access(pool=selected).named("snx32_tfrc_access"),
    NexinPair(first=four, second=free, pair=pair).named("snx4_snx32_assembly"),
    NexinPair(first=pair, second=returning1, pair=selected).named("snx32_tfrc_selection"),
    SortingHandoff(motor=team, selected=selected, pair=pair, delivered=waiting,
                   atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
