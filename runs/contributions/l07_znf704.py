"""Conditional repression of the PER2 portion of the CLOCK response.

Q6ZNC4 GO:0003700 row 902012 is inferred. Human cell promoter and
expression data (PMID 32651256) link ZNF704 and SIN3A to PER2 repression.
The supplied pulse counts preassembled competent sets distinct from
the ES-specific FAM60A complex. No second histone erasure flux. Track
only occupancy over a short interval with conserved binding capacity.

Supply 1 U CLOCK-BMAL1 in the existing clock comparison. Add 1 U
ZNF704-SIN3A and follow the PER family completion total. Assume one
third of PER weight is PER2 and only this share can be fully blocked.
Unused weight returns to background. No change to upstream NAMPT share.
"""

from cellmodel import Component, Quantity, Stock, U, function
from runs.contributions.l04_tead1 import TeadOccupancy
from runs.nuclear_inventory import cell, nucleus


@function(units_of="weight")
def remaining(weight: Quantity, vacant: Quantity, blocked: Quantity) -> Quantity:
    total = vacant + blocked
    return weight - weight * (blocked / total) / 3 if total.value else weight


class Per2Repression(TeadOccupancy):
    source = "PMID 32651256. Borrow the 1 T unit-input binding and 2 T residence of TEAD1."


factor = cell.stock(nucleus, "znf704_sin3a_sets", U)
vacant = cell.stock(nucleus, "per2_promoter_units", U)
blocked = cell.stock(nucleus, "per2_znf704_sin3a", U)
start: dict[Stock, Quantity] = {factor: 0 * U, vacant: 1 * U, blocked: 0 * U}
binding = Per2Repression(factor=factor, site=vacant, occupied=blocked)
parts: tuple[Component, ...] = (binding,)
