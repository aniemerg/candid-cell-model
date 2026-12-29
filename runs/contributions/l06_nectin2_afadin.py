"""At fixed nectin-3 input vary the available nectin-2alpha tails
on pre-existing junctions. Follow long afadin access to JAM-A and
the shared filament pool. Each tether counts one polymer unit.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_afadin import AfadinChoice, long, short, filament
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NectinTwoChoice(AfadinChoice):
    source = (
        "R-HSA-419003 PMID 10225955 nectin and afadin PDZ interaction. "
        "Select nectin-2alpha, assume competition by both isoforms. "
        "Borrow nectin-3 1/(U T) association, 1 T long and 2 T short "
        "residence, 2 T filament dwell for long afadin only. Assume "
        "stable opposing contact throughout the binding pulse."
    )


tail, linkable, occupied, tether = (cell.stock(cytosol, name, U) for name in (
    "nectin2a_tail", "nectin2a_long_afadin", "nectin2a_short_afadin", "nectin2a_long_afadin_actb",
))
parts: tuple[Component, ...] = (
    Access(pool=short).named("short_afadin_access"),
    NectinTwoChoice(tail=tail, long=long, short=short, linkable=linkable,
                    occupied=occupied, polymer=filament, tether=tether),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (tail, linkable, occupied, tether)}
