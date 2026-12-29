"""R-HSA-9770557, human CFIm (Kim et al. 2010).

Resolve the CPSF6-1 homotypic variant. Count NUDT21 homodimer
formation followed by two CPSF6-1 additions. Assume sequential capture
for bookkeeping, no obligate order inferred. No Nudix hydrolysis.
Keep the starting assembled cohort and add only optional free subunits.
Each assembled tetramer contains two of each, including units held
on the FOS A complex. Assembly increases CFIm available for distal
PAS use on the minor cohort. Assume negligible disassembly during
this short pulse, with no subunit synthesis or removal.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l04_cpsf6 import cfim
from runs.nuclear_inventory import cell, nucleus


class CFImAssembly(Component):
    source = (
        "Assume 1 T encounters at unit partners as for CPA recruitment. "
        "Pair rate includes a 1/2 symmetry factor so unit NUDT21 loses "
        "one U/T initially. Assume a 2/T ceiling on CPSF6-1 availability."
    )
    small: Stock = reads_amount(U)
    large: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    partial: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(large, capacity=ceiling * large, grant=proportional)
    pair = cycle(rate=association * small * small / 2,
                 per_cycle=[spend(2, small), form(1, dimer)])
    first = cycle(rate=association * dimer * large,
                  per_cycle=[move(1, dimer, partial), spend(1, large)])
    second = cycle(rate=association * partial * large,
                   per_cycle=[move(1, partial, complete), spend(1, large)], publish_extent=True)


small = cell.stock(nucleus, "available_nudt21", U)
large = cell.stock(nucleus, "available_cpsf6_isoform1", U)
dimer = cell.stock(nucleus, "nudt21_dimer", U)
partial = cell.stock(nucleus, "nudt21_dimer_one_cpsf6", U)
parts: tuple[Component, ...] = (
    CFImAssembly(small=small, large=large, dimer=dimer, partial=partial, complete=cfim),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (small, large, dimer, partial)}
