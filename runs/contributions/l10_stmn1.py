"""Sequester two dimers per active stathmin before track repair.

At equal finite soluble tubulin compare no STMN1 against 0.25 U.
At fixed shrinkage, reduced replacement can favor net polymer loss.
Observe l06_ift74 polymer and delivery to ciliary repair. Include twice
the T2S amount alongside soluble, polymer, loaded train, delivered cargo
and cumulative repair extent for the tubulin balance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_ift74 import soluble
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class StathminTrap(Component):
    source = (
        "R03 P16949 GO:0007019 and GO:0015631. PMID 9312271 reports "
        "nonpolymerizing T2S complexes in vitro. Resolve only sequestration "
        "without an independent catastrophe term. Lump both captures. "
        "At unit free dimer and 0.25 U active STMN1 assume dimer demand "
        "matches 0.5 U/T basal polymerization, and assume a 4 T residence "
        "like l06_ift74 polymer. No phosphorylation change during the pulse."
    )
    dimer: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    bind = cycle(rate=capture * dimer * dimer * free,
                 per_cycle=[spend(2, dimer), move(1, free, occupied)],
                 publish_extent=True)
    dissociate = cycle(rate=release * occupied,
                       per_cycle=[form(2, dimer), move(1, occupied, free)])


free = cell.stock(cytosol, "binding_competent_stmn1", U)
bound = cell.stock(cytosol, "stmn1_tubulin_pair", U)
trap = StathminTrap(dimer=soluble, free=free, occupied=bound)
# Sequestration here and the loss that came with the ERBB4s80-driven
# source in l07_stmn1_erbb4 both draw the binding-competent pool, so
# its one sharing policy sits here with the owner of the stock.
parts: tuple[Component, ...] = (trap, Access(pool=free).named("binding_competent_stmn1_access"))
# Closed binding cohort on the IFT pulse timescale, initially unoccupied.
start: dict[Stock, Quantity] = {free: 0.25 * U, bound: 0 * U}
