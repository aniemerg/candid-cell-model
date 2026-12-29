"""PMID 19200523 supports the human motile cilium requirement.
PMC10774353 Fig 1c,d resolves two copies each of Rsph9, Rsph4a
and Rsph1 in a mammalian head. Borrow this stoichiometry for the
respiratory RS1/RS2 pulse. Supply individual chains in place of
the l01_rsph4a matched sets. Its precursor stocks already reserve
both RSPH1 arms. No additional neck or transport event.

Vary RSPH9 at fixed RSPH4A and compare NME5 use and ARMC2 loading.
Count one of each chain per intermediate, two per body and per
assembled spoke head, hence four of each for a complete RS1:2 set.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_rsph4a import body
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SpokeHalfContact(SkaPairing):
    source = (
        "Assume reversible 1:1 contact before symmetry completion "
        "with 1/(U T) association and a 2 T mean residence."
    )


class SymmetricBody(Component):
    source = (
        "Assume unordered encounters with 1 T depletion time at "
        "unit half-body input and stable completion. Assembly order "
        "is illustrative, not established by the structure."
    )
    half: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    join = cycle(rate=association * half * half / 2,
                 per_cycle=[spend(2, half), form(1, complete)], publish_extent=True)


four, nine, half = states = tuple(cell.stock(cytosol, name, U) for name in (
    "mobile_rsph4a_chain", "mobile_rsph9_chain", "rsph4a_rsph9_half_body",
))
parts: tuple[Component, ...] = (
    SpokeHalfContact(first=four, second=nine, pair=half),
    Access(pool=half).named("rsph9_half_body_access"),
    SymmetricBody(half=half, complete=body),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
