"""PMID 23015594 and doi:10.1038/s41467-024-54247-5.
Human POC1A:POC1B heterodimers crosslink the inner scaffold.
Allow some dimers to form before wall incorporation. Endogenous
POC5 contacts permissive. Retain existing paths for unpaired B.

At equal free B and wall inputs vary A and compare FAM161A
recruitment and CPLANE positioning before wall closure. Count B
across material, dimer and built. Retained A counts only the A
chain in the dimer-derived subset of built sites. The wall balance
includes each new site once via built. Closed pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l08_ccdc15 import material, vacant, built
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PocDimer(SkaPairing):
    source = "Assume 1/(U T) pairing and 2 T residence as in lumenal capture."


class InnerCrosslink(Component):
    source = (
        "Assume one competent wall position per dimer, fixed for the "
        "growth window. Borrow CEP44 incorporation rate 0.5/(U T)."
    )
    dimer: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    wall: Stock = reads_amount(U)
    resident: Stock = reads_amount(U)
    on = parameter(0.5 / (U * T), nonnegative=True)
    insert = cycle(rate=on * dimer * site, publish_extent=True,
                   per_cycle=[move(1, site, wall), spend(1, dimer), form(1, resident)])


free, paired, retained = states = tuple(cell.stock(cytosol, name, U) for name in (
    "mobile_poc1a", "poc1a_poc1b_dimer", "incorporated_poc1a",
))
parts: tuple[Component, ...] = (
    PocDimer(first=free, second=material, pair=paired),
    Access(pool=paired).named("poc1a_poc1b_access"),
    InnerCrosslink(dimer=paired, site=vacant, wall=built, resident=retained),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
