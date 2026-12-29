"""Supply an EJC-independent, post-termination host RNA cohort.

R-HSA-927789 and human termination-factor work in PMC2265754
support eRF3 association with UPF1 and protection by nearby PABPC1.
Resolve an effective fraction of encounters without such protection.
This parameter absorbs positioning rather than measuring poly(A) length.
The supplied cohort excludes prior GTP use and eRF1 departure. Only
prematurely terminated messages without a downstream junction enter.
Assume sufficient downstream cofactors for SMG1C handoff.

At matched added RNA compare fully protected and accessible encounters.
Track shared release factor availability for the EJC route and kinase
docking before phosphorylation. Count the encounter in eRF3, UPF1 and
RNA balances. Docking returns eRF3 but retains UPF1 with the message
and kinase. No second UPF1 recruitment via the generic qualifying pool.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l04_smg1 as nmd, l04_surf as surf
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class JunctionIndependentEncounter(Component):
    source = (
        "R-HSA-927789. Borrow SURF 1/T unit encounters and SMG1C "
        "capture. Assume half encounters unobstructed by proximal PABPC1. "
        "Use existing allocations for UPF1, eRF3 and SMG1C."
    )
    message: Stock = reads_amount(U)
    reader: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    accessible = parameter(0.5, within=(0, 1))
    association = parameter(1 / (U * U * T), nonnegative=True)
    recruitment = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(
        rate=accessible * association * reader * factor * message,
        per_cycle=[spend(1, reader), spend(1, factor), spend(1, message), form(1, bound)],
        publish_extent=True,
    )
    recruit = cycle(
        rate=recruitment * kinase * bound,
        per_cycle=[spend(1, kinase), spend(1, bound), form(1, factor), form(1, docked)],
        publish_extent=True,
    )


message = cell.stock(cytosol, "ejc_independent_ptc_rna", U)
bound = cell.stock(cytosol, "ejc_independent_upf1_erf3_rna", U)
route = JunctionIndependentEncounter(message=message, reader=nmd.upf1, factor=surf.erf3,
                                     bound=bound, kinase=nmd.active, docked=nmd.docked)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {message: 0 * U, bound: 0 * U}
