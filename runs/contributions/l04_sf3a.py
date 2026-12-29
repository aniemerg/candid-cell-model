"""CPX-2565 copy counts unresolved. Use the heterotrimer described
by RefSeq Gene 8175 and PMID 10882114, with one SF3A1, SF3A2 and
SF3A3 per functional unit. Model nuclear availability by lumping
trimer formation and import. The optional 15S input already contains
SF3b and is independent of the DDX42 cohort. Assume remaining
partners permissive. Hold SF3a with the resulting 17S particle
through its downstream recycling.

Compare low and unit SF3A2 with equal 15S, SF3A1 and SF3A3 pulses
for U2AF-dependent recognition and CHD1 access. Free trimer plus
maturation extent counts committed copies of each subunit.
One 15S particle becomes one usable U2. No extra RNA production.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_u2af import free_u2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Sf3aAssembly(Component):
    source = "Assume 1 T unit-partner assembly and 1 T capture, as in DDX42 processing."
    a1: Stock = reads_amount(U)
    a2: Stock = reads_amount(U)
    a3: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    formation = parameter(1 / (U * U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(rate=formation * a1 * a2 * a3,
                     per_cycle=[spend(1, a1), spend(1, a2), spend(1, a3), form(1, trimer)])
    complete = cycle(rate=capture * trimer * precursor,
                     per_cycle=[move(1, precursor, ready), spend(1, trimer)], publish_extent=True)


a1, a2, a3 = (cell.stock(cytosol, name, U) for name in ("free_sf3a1", "free_sf3a2", "free_sf3a3"))
trimer = cell.stock(nucleus, "available_sf3a", U)
precursor = cell.stock(nucleus, "additional_u2_15s", U)
parts: tuple[Component, ...] = (
    Sf3aAssembly(a1=a1, a2=a2, a3=a3, trimer=trimer, precursor=precursor, ready=free_u2),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (a1, a2, a3, trimer, precursor)}
