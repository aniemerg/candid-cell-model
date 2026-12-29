"""Q9Y5J1, CPX-2688, PMID 34516797. Use individual nuclear inputs
instead of supplying the intact module. At fixed UTP6 compare UTP18
availability and follow PWP2 incorporation, TBL3 capture and pre-40S
output. Count one of each in the pair and all downstream UTP-B sets.

Set aside from the shared cell (the leading underscore keeps the loader from reading it):
l05_utp6 already declares the same capture of UTP6 by UTP18 on the same three stocks,
with the same access, supply and loss. Loading both would run the reaction twice.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l06_pwp2 import module
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l05_utp6 import utp18
from runs.contributions.l05_utp6 import utp6


class Utp18Assembly(CapPartner):
    source = (
        "Borrow yeast module organization doi:10.1038/s41598-017-03034-y "
        "as in PWP2. CPX-2688 leaves multiplicity unresolved. Assume "
        "one functional equivalent apiece and reversible loading at "
        "1/(U T) with 2 T residence as for PWP2-WDR36."
    )


parts: tuple[Component, ...] = (
    Utp18Assembly(cap=utp6, partner=utp18, occupied=module, association=1 / (U * T)),
    *(rule for stock, name in ((utp6, "utp6"), (utp18, "utp18")) for rule in (
        Access(pool=stock).named(name + "_access"),
        synthesis(stock, 0 * U / T, source="Optional nuclear delivery to UTP-B."),
        degradation(stock, 0.1 / T, source="Match 10 T free PWP2 lifetime."),
    )),
)
start: dict[Stock, Quantity] = {}
