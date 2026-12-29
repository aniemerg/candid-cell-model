"""UPF-Q5T2D3-P46783. OTUD3 and USP21 also erase the ZNF598 mark on
stalled ribosomes.

PMID 32011234 (Garshott et al. 2020, 293T cells, read at PMC7064338):
OTUD3 and USP21 remove ubiquitin from eS10 (RPS10) and uS10 (RPS20)
and raise read-through of a poly(A) stall. Knockout of either lowers
read-through and slows eS10 demodification after UV, with eS10 still
marked at 24 h without OTUD3 against 16 h for full removal in parental
cells. Combining the two gave no synergy.

l09_otud1_rps10 added the reverse step for OTUD1 only and left these
out. Both now act on the same marked 80S pool and return it to the
unmarked stall, which either reads through or is marked again. OTUD3
is the free pool of l09_otud3, so K6 and K11 ubiquitin dimers that
hold OTUD3 slow ribosome editing. Turn on the l06_rqc stall hazard
and compare read-through chains and RQT splitting with either enzyme
removed. No stalls form by default. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_splitting import stalled, tagged
from runs.contributions.l09_otud1_rps10 import CollisionEditing
from runs.contributions.l09_otud3 import active as otud3
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SecondEditing(CollisionEditing):
    source = (
        "PMID 32011234 for eS10 and uS10 removal, no enzyme rate. Assume "
        "0.5/(U T), half the 1/(U T) assumed for OTUD1, so the three "
        "erasers together stay below dilute ZNF598 marking (3/T). eS10 "
        "and uS10 are one marked state. Ubiquitin stays buffered as in "
        "l06_splitting."
    )


# Separate from the nuclear USP21 pulse of l09_usp21.
usp21 = cell.stock(cytosol, "cytosolic_active_usp21", U)
parts: tuple[Component, ...] = (
    SecondEditing(enzyme=otud3, marked=tagged, unmarked=stalled,
                  activity=0.5 / (U * T)).named("l09_otud3_mark_erasure"),
    SecondEditing(enzyme=usp21, marked=tagged, unmarked=stalled,
                  activity=0.5 / (U * T)).named("l09_usp21_mark_erasure"),
    synthesis(usp21, 0.1 * U / T, source="Assume balanced supply at 1 U, as for OTUD3."),
    degradation(usp21, 0.1 / T, source="Borrow the 10 T lifetime of l09_otud3."),
)
start: dict[Stock, Quantity] = {usp21: 1 * U}
