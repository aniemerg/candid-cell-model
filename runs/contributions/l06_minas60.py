"""P0DW28, PMID 35393574. Resolve the MINAS-60 microprotein
separately from RBM10 splicing protein. Human nucleolar association
and negative regulation of LSU export motivate a reversible delay
on GTPBP4-bearing particles. Assume no direct GTPase inhibition or
binary contact. Compare DDX55 export and GTPBP4 recovery between
matched early and low-MINAS late-cycle inputs. Held particles count
one pre-60S, one GTPBP4 and one MINAS-60 each. No chain loss.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l06_gtpbp4 import bound
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class MinasRetention(CapPartner):
    source = (
        "Use 1 T encounter at unit inhibitor and 2 T residence "
        "against the 1 T completion at unit GTP. Treat MRTO4 as "
        "permissive. Limit degradation to free MINAS-60."
    )


free = cell.stock(nucleus, "nucleolar_minas60", U)
held = cell.stock(nucleus, "minas60_gtpbp4_pre60s", U)
parts: tuple[Component, ...] = (
    MinasRetention(cap=bound, partner=free, occupied=held, association=1 / (U * T)),
    Access(pool=free).named("minas60_access"),
    synthesis(free, 0 * U / T, source="Optional phase-specific nucleolar input."),
    degradation(free, 0.1 / T, source="Borrow 10 T free GTPBP4 lifetime."),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
