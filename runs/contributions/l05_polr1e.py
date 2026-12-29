"""Q9GZS1, PMID 34671025 and 34887565. Human Pol I carries one
RPA49:RPA34 pair alongside the catalytic core and stalk. Resolve
the pair before POLR1B in a subset of complementary sets. Order
is bookkeeping, with stable retention once recruited. Initial Pol I
and existing complete sets already contain POLR1E and POLR1G.

Reassign part of l07_polr1b.partial to incomplete, supply matched
RPA34 and compare 47S and processome uptake across RPA49 inputs.
Count one of each in the dimer, RPA2-ready sets and complete Pol I
through existing disposal. No second polymerase turnover.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l07_polr1b as pol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class RpaPair(Component):
    source = "Borrow POLR1B 2/(U T) encounter, assume a 2 T free dimer residence."
    rpa49: Stock = reads_amount(U)
    rpa34: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    off = parameter(0.5 / T, nonnegative=True)
    pair = cycle(rate=pol.assembly.association * rpa49 * rpa34,
                 per_cycle=[move(1, rpa49, dimer), spend(1, rpa34)])
    split = cycle(rate=off * dimer, per_cycle=[move(1, dimer, rpa49), form(1, rpa34)])


rpa49, rpa34, dimer, incomplete = (cell.stock(nucleus, name, U) for name in (
    "unassembled_polr1e", "unassembled_polr1g", "rpa49_rpa34", "pol_i_without_rpa49_rpa34_rpa2",
))
parts: tuple[Component, ...] = (
    RpaPair(rpa49=rpa49, rpa34=rpa34, dimer=dimer),
    pol.PolICompletion(subunit=dimer, partial=incomplete, complete=pol.partial).named("pol_i_pair_loading"),
    pol.RemodelerAccess(pool=dimer).named("pol_i_dimer_access"),
    *(rule for stock, label in ((rpa49, "polr1e"), (rpa34, "polr1g")) for rule in (
        pol.RemodelerAccess(pool=stock).named(label + "_access"),
        synthesis(stock, 0 * U / T, source="Optional nucleolar input."),
        degradation(stock, 0.1 / T, source="Match free POLR1B lifetime."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (rpa49, rpa34, dimer, incomplete)}
