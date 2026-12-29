"""Reactome R-HSA-9948070, CPX-7722 physical evidence (0 ratios unresolved).

POMGNT1 stem binding and cell complementation in PMC4995984 support
FKTN recruitment during core-M3 processing. Model this scaffolding
function rather than assigning another sugar transfer. Assume FKRP and
RXYLT1 capture releases the scaffold and makes a functional set for
l03_dystroglycan. One partner equivalent each, order hypothetical.
Pre-existing linker synthesis and degradation stay with that module.
Only separately supplied unassembled subunits enter here.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l03_dystroglycan import golgi_stock, linker
from runs.protein_turnover import synthesis, degradation


class LinkerRecruitment(Component):
    source = (
        "Assume reversible docking at 1/(U T) and 0.5/T departure, "
        "then 1/T completion at unit partners. No substrate processing "
        "until assembly. Unincorporated subunits stable during the pulse."
    )
    scaffold: Stock = reads_amount(U)
    fktn: Stock = reads_amount(U)
    fkrp: Stock = reads_amount(U)
    rxylt: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    completion = parameter(1 / (U * U * T), nonnegative=True)
    limit = parameter(2 * U / T, nonnegative=True)
    access = share(scaffold, capacity=limit, grant=proportional)
    recruit = cycle(rate=binding * scaffold * fktn,
                    per_cycle=[spend(1, scaffold), spend(1, fktn), form(1, bound)])
    detach = cycle(rate=release * bound,
                   per_cycle=[spend(1, bound), form(1, scaffold), form(1, fktn)])
    join = cycle(rate=completion * bound * fkrp * rxylt,
                 per_cycle=[spend(1, bound), spend(1, fkrp), spend(1, rxylt),
                            form(1, scaffold), form(1, active)], publish_extent=True)


scaffold, fktn, fkrp, rxylt, bound = (
    golgi_stock(name) for name in ("pomgnt1", "fktn", "fkrp", "rxylt1", "pomgnt1_fktn")
)
assembly = LinkerRecruitment(scaffold=scaffold, fktn=fktn, fkrp=fkrp, rxylt=rxylt,
                             bound=bound, active=linker)
supply = synthesis(scaffold, 0.05 * U / T, source="Balanced Golgi delivery at 1 U.")
loss = degradation(scaffold, 0.05 / T, source="Borrow linker lifetime of 20 T for free POMGNT1.")
parts: tuple[Component, ...] = (assembly, supply, loss)
start: dict[Stock, Quantity] = {
    scaffold: 1 * U, fktn: 0 * U, fkrp: 0 * U, rxylt: 0 * U, bound: 0 * U,
}
