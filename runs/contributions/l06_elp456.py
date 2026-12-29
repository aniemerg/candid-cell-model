"""Replace intact ring input by free partners. At fixed ELP4 and
ELP5 vary ELP6 and follow core docking, cm5U and ALKBH8 substrate.
A ring or holoenzyme contains two equivalents of each partner.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_elp2 import ring
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RingAssembly(Component):
    source = (
        "CPX-1949, PMID 17320508. Count two ELP4:ELP5:ELP6 allotments "
        "per ring without requiring stable free trimers. Assume one "
        "allotment/T at unit partners and 1/T initial fractional use "
        "at 1 U paired inventory. Keep the extra cohort closed during "
        "assembly. PMID 35579278 EV2 Tab3 rows 5287 and 7590 estimate "
        "about 30700 copies each for ELP6 and ELP5 in primary human "
        "hepatocytes. Motivate matched inputs only, no active fraction "
        "or copy-to-U conversion. Holoenzyme loss stays in l04_elp3."
    )
    four: Stock = reads_amount(U)
    five: Stock = reads_amount(U)
    six: Stock = reads_amount(U)
    matched: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    pairing = parameter(1 / (U * U * T), nonnegative=True)
    closure = parameter(0.5 / (U * T), nonnegative=True)
    allocate = cycle(rate=pairing * four * five * six,
                     per_cycle=[spend(1, four), spend(1, five), spend(1, six), form(1, matched)])
    close = cycle(rate=closure * matched * matched,
                  per_cycle=[spend(2, matched), form(1, complete)], publish_extent=True)


four, five, six, matched = (
    cell.stock(cytosol, name, U) for name in ("free_elp4", "free_elp5", "free_elp6", "elp456_allotments")
)
assembly = RingAssembly(four=four, five=five, six=six, matched=matched, complete=ring)
parts: tuple[Component, ...] = (assembly,)
start: dict[Stock, Quantity] = {s: 0 * U for s in (four, five, six, matched)}
