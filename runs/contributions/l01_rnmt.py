"""Account for nuclear cap-0 supply to CMTR1 and the PCIF1 export cohort.

Compare the amount reaching CMTR1 with an optional A-first precursor
pulse and with RNMT absent from the reaction. Count one message across
precursor, cap-0 and all downstream Am and m6Am states. Each RNMT event
uses one SAM and adds one SAH. Count N7 methylation as eligibility for
cap binding, without inferring actual occupancy or changing bulk messages.

O43148 rows 39730 and 39753. Mol Cell 44 (2011) 585–596 supports the
active RNMT–RAM complex. Assume completed guanylation on input and use
the same one-donor equation as l04_cmtr1, illustrative 1/T at 4 U SAM
and 1 U active enzyme. No measured conversion to model time.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l04_cmtr1 import cap0
from runs.contributions.l04_prmt5 import SmTransfer
from runs.contributions.l07_kmt2a import sam, sah
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class CapZeroFormation(SmTransfer):
    source = "O43148. One N7 methyl group per guanylated A-first message."


active = cell.stock(nucleus, "active_rnmt_ram", U)
precursor = cell.stock(nucleus, "guanylated_first_a_before_n7", U)
writer = CapZeroFormation(enzyme=active, donor=sam, spent=sah, substrate=precursor, product=cap0)
parts: tuple[Component, ...] = (
    writer,
    synthesis(active, 0.1 * U / T, source="Assume balanced RNMT–RAM assembly and import."),
    degradation(active, 0.1 / T, source="Borrow illustrative 10 T CMTR1 lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, precursor: 0 * U}
