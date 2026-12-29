"""Compete for a supplied tubulin pulse in the motile cilium scenario.

At fixed SAXO1 erosion, vary nonciliary polymer capture and follow delivery,
exposed + protected track and l12_tekt2 insertion. Treat retired capacity
as positions available for repair. Count replacement dimers via cumulative
repair extent, including those subsequently lost. No length extrapolation.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount,
    share, spend,
)
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l12_saxo1 import lost, exposed
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TubulinTransit(Component):
    source = (
        "Q96LB3 row 619768 (IDA), PMID 23990561. IFT74-IFT81 tubulin "
        "binding and human ciliogenesis support one resolved cargo site "
        "per module. Assume other train components and motors in excess. "
        "One slot per dimer, pooled return delay, no passive entry. "
        "Model competing reversible cytoplasmic incorporation at buffered "
        "nucleotide supply. Match the illustrative 1 T transit in l12_saxo1."
    )
    soluble: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    returning: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    vacancy: Stock = reads_amount(U)
    intact: Stock = reads_amount(U)
    ceiling = parameter(3 / T, nonnegative=True)
    allocation = share(soluble, capacity=ceiling * soluble, grant=proportional)
    capture = parameter(0.5 / T, nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    binding = parameter(2 / (U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    recycling = parameter(1 / T, nonnegative=True)
    incorporation = parameter(1 / (U * T), nonnegative=True)
    grow = flow(source=soluble, target=polymer, rate=capture * soluble)
    shrink = flow(source=polymer, target=soluble, rate=release * polymer)
    load = cycle(rate=binding * soluble * empty,
                 per_cycle=[spend(1, soluble), move(1, empty, loaded)])
    deliver = cycle(rate=transit * loaded,
                    per_cycle=[move(1, loaded, returning), form(1, cargo)], publish_extent=True)
    reset = flow(source=returning, target=empty, rate=recycling * returning)
    repair = cycle(rate=incorporation * cargo * vacancy,
                   per_cycle=[spend(1, cargo), move(1, vacancy, intact)], publish_extent=True)


soluble = cell.stock(cytosol, "free_tubulin_dimers", U)
polymer = cell.stock(cytosol, "microtubule_dimers", U)
empty = cell.stock(cytosol, "available_ift74_81", U)
loaded = cell.stock(cilium, "ift74_81_tubulin", U)
returning = cell.stock(cilium, "unloaded_ift74_81", U)
cargo = cell.stock(cilium, "delivered_tubulin_dimers", U)
traffic = TubulinTransit(soluble=soluble, polymer=polymer, empty=empty, loaded=loaded,
                         returning=returning, cargo=cargo, vacancy=lost, intact=exposed)
# Growth, anchoring and tip routes across the cell spend this polymer
# pool, so it is allocated proportionally above a finite ceiling.
parts: tuple[Component, ...] = (traffic, Access(pool=polymer).named("microtubule_dimer_access"))
# Closed module pulse. Scale cargo U to the dimers needed for one track U.
# At 0.25 U available modules, initial competing hazards are equal.
start: dict[Stock, Quantity] = {
    soluble: 0 * U, polymer: 0 * U, empty: 0.25 * U, loaded: 0 * U, returning: 0 * U, cargo: 0 * U,
}
