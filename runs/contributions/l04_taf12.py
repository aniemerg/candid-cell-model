"""PMID 7729427 places TAF11 and TAF12 in the same machinery.
Human core-TFIID cryo-EM doi:10.1038/nature11791 supports two
TAF4:TAF12 units. Assemble these on a matched supply of remaining
partners before existing TAF11:TAF13:TBP placement. No direct
TAF11:TAF12 heterodimer assumed. Use the existing cytosolic assembly
boundary and downstream nuclear delivery. Compare TAF12 templates
at equal TAF4 and TBP module supply for TFIID formation and Pol II
initiation. Count one TAF12 per pair and two in each scaffold
through final assembly. Replace equivalent preassembled input.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions import l04_taf11_13 as early
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CoreScaffold(Component):
    source = "Borrow TAF11-TBP timing at unit partners, with symmetry correction for identical pairs."
    paired: Stock = reads_amount(U)
    remaining: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    join = cycle(rate=assembly * remaining * paired * paired / 2,
                 per_cycle=[move(1, remaining, scaffold), spend(2, paired)], publish_extent=True)


four, left, initial_left = early.taf_supply("taf4")
twelve, right, initial_right = early.taf_supply("taf12")
paired = cell.stock(cytosol, "taf4_taf12", U)
remaining = cell.stock(cytosol, "tfiid_sets_without_tbp_taf2_4_7_11_12_13", U)
parts: tuple[Component, ...] = (
    *left, *right,
    early.Access(pool=paired).named("taf4_12_access"),
    early.CapPartner(cap=four, partner=twelve, occupied=paired,
                     association=1 / (U * T)).named("taf4_12_pair"),
    CoreScaffold(paired=paired, remaining=remaining, scaffold=early.rest),
)
start: dict[Stock, Quantity] = {paired: 0 * U, remaining: 0 * U, **initial_left, **initial_right}
