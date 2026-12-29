"""Conditional PRDM6-associated H4 writing on newly deposited tails.

PMC2683064 reports H4 activity in immunoprecipitates from HEK293
cells expressing murine isoforms. Q9NQX0 annotates K20 by similarity.
Model only an explicitly supplied, catalytically competent nuclear
complex in a vascular precursor context. Intrinsic human PRDM6
activity and partner identity remain unresolved. No smooth-muscle
G9a response is inferred from this experiment.

At matched H4C1 input this route competes with SETD8 for K20me0.
Both feed the same L3MBTL1 bridge substrate. Each transfer preserves
the K20 position and converts one SAM into one SAH.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l07_l3mbtl1 import h4k20me1
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_prdm2 import k20
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Prdm6Writing(Component):
    source = "RHEA:60344. Borrow SETD8 0.3/T at unit donor and complex, proton buffered."
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    k = parameter(0.3 / (U * U * T), nonnegative=True)
    write = cycle(rate=k * enzyme * donor * free,
                  per_cycle=[move(1, free, marked), move(1, donor, spent)], publish_extent=True)


active = cell.stock(nucleus, "prdm6_associated_h4_writer", U)
parts: tuple[Component, ...] = (
    Prdm6Writing(enzyme=active, donor=sam, spent=sah, free=k20, marked=h4k20me1),
    RemodelerAccess(pool=k20).named("h4k20me0_access"),
    synthesis(active, 0 * U / T, source="Conditional pulse with partners already assembled."),
    degradation(active, 0.05 / T, source="Assume SETD8 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
