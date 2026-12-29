"""R-HSA-77095. Model early cap recognition on the RNMT product.

The human CMTR1 substrate structure (PMID 24402442) places the
methylguanosine in a deep pocket. Assume exclusive cap access during
CBC occupancy and reversible exposure for CMTR1. This is a steric
hypothesis, not measured inhibition. The CTD and TFIIF context is
implicit after RNGTT release. This state retains a 2'-OH on the first
adenosine, separate from the later CBC-Am pool in l09_srrt. Count
both in CBC totals. Early occupancy competes with snRNA export and
delays the appearance of PCIF1 substrate.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l04_cmtr1 as first, l04_igf2bp2 as binding, l09_srrt as cap
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class EarlyCapRecognition(binding.LeaderThreeBinding):
    source = "R-HSA-77095. One CBC per cap. Borrow 1 T unit capture and residence as in l09_srrt."


occupied = cell.stock(nucleus, "cbc_cap_zero_first_a", U)
parts: tuple[Component, ...] = (
    Access(pool=first.cap0).named("cap_zero_access"),
    EarlyCapRecognition(factor=cap.free, message=first.cap0, occupied=occupied),
)
start: dict[Stock, Quantity] = {occupied: 0 * U}
