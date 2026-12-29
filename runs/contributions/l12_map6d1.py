"""PMID 16837464 and doi:10.1371/journal.pone.0114905.
Use neuronal MAP6D1 and select DHHC15 from the HEK293 acylation
screen. Resolve the three N-terminal sites by number occupied.
Assume Golgi retention after the first transfer excludes lattice
binding. No deacylation in the initial redistribution pulse.

At fixed precursor compare DLG4 recovery and accessible microtubule
lattice. Count one tubulin dimer per bound molecule. One CoA returns
per chain, with one, two or three chains in the Golgi states.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_zdhhc15 import active, acyl_c, coa
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GolgiRetention(Component):
    source = (
        "Borrow DLG4 0.25/(U² T) per accessible site and assume "
        "equivalent positions. Use 1/(U T) microtubule capture "
        "and 2 T residence for unmodified protein."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    one: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    transfer = parameter(0.25 / (U * U * T), nonnegative=True)
    _rate = transfer * enzyme * donor
    first = cycle(rate=3 * _rate * bare, per_cycle=[move(1, bare, one), move(1, donor, product)])
    second = cycle(rate=2 * _rate * one, per_cycle=[move(1, one, two), move(1, donor, product)])
    third = cycle(rate=_rate * two, per_cycle=[move(1, two, three), move(1, donor, product)])


bare, bound, one, two, three = states = tuple(cell.stock(cytosol, "map6d1_" + key, U)
                                            for key in ("bare", "lattice", "golgi_1", "golgi_2", "golgi_3"))
parts: tuple[Component, ...] = (
    Access(pool=bare).named("map6d1_access"),
    SkaPairing(first=bare, second=polymer, pair=bound).named("map6d1_lattice"),
    GolgiRetention(enzyme=active, donor=acyl_c, product=coa, bare=bare, one=one, two=two, three=three),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
