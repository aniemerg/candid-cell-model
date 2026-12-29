"""Compare endosomal VEGFR2 and arrestin cargo uptake as UBQLN2
occupies EPN1. Count one EPN1 and tagged receptor in each new state.
The captured state also reserves a neck. Preserve receptor marks.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions import l01_epn2 as pits
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_kiaa0319 import DirectSelection
from runs.contributions.l11_ubqln2 import epn1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EpsinContact(SkaPairing):
    source = (
        "Q9Y6I3 PMIDs 28717225 and 23187125 endothelial epsins and "
        "ubiquitinated VEGFR2 uptake. Assume competition with UBQLN2 "
        "for one free EPN1. Borrow EPN2 encounter 1/(U T), off 0.5/T."
    )


class Unmask(Component):
    source = (
        "Borrow EPN2 dynamin-dependent neck entry and 1/T unmasking. "
        "Use the same endosomal destination and retain ubiquitin."
    )
    entered: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    release = cycle(rate=turnover * entered,
                    per_cycle=[move(1, entered, inside), form(1, adaptor)], publish_extent=True)


bound, captured, entered = (cell.stock(cytosol, name, U) for name in (
    "epn1_ub_vegfr2", "neck_epn1_ub_vegfr2", "entered_epn1_ub_vegfr2"))
parts: tuple[Component, ...] = (
    EpsinContact(first=epn1, second=pits.tagged, pair=bound),
    Access(pool=pits.tagged).named("epsin_vegfr2_access"),
    Access(pool=bound).named("epn1_vegfr2_access"),
    DirectSelection(surface=bound, pit=pits.neck, captured=captured, internal=entered,
                    membrane=pits.bud, patch=pits.coated, epsin=pits.membrane, coat=pits.lattice,
                    adaptor=pits.amph, team=pits.dynamin, donor=pits.gtp, released=pits.gdp,
                    pi=pits.phosphate_c).named("epn1_vegfr2_entry"),
    Unmask(entered=entered, adaptor=epn1, inside=pits.inside).named("epn1_unmask"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (bound, captured, entered)}
