"""Follow the extracellular type I collagen aldehydes supplied by BMP1 and LOX.

Reactome R-HSA-2002466 is already represented by l09_bmp1. Extend its
one-site cohort for a soft-tissue C-telopeptide context. Eyre et al.,
JBC 2019 S0021925820363110, Fig 5 (bovine cornea peptide MS), support
aldol dimers. Model the proposed labile association with a neighboring
glycosylated helical hydroxylysine as an optional second step. Ignore
hydrolysis artifacts and distinguish site counts from whole molecules.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_bmp1 import aldehyde
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FibrilCondensation(Component):
    source = (
        "Assume nonenzymatic condensation and buffered water. Absorb "
        "alignment and pair symmetry in the effective rate, giving initial "
        "loss of 0.5 U/T from 1 U aldehyde, slower than unit LOX. "
        "Use the same encounter scale for a separate finite cohort of "
        "adjacent acceptor sites with illustrative 4 T mean residence."
    )
    aldehyde: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    associated: Stock = reads_amount(U)
    condensation = parameter(0.25 / (U * T), nonnegative=True)
    association = parameter(0.25 / (U * T), nonnegative=True)
    dissociation = parameter(0.25 / T, nonnegative=True)
    condense = cycle(rate=condensation * aldehyde * aldehyde,
                     per_cycle=[spend(2, aldehyde), form(1, dimer)], publish_extent=True)
    bind = cycle(rate=association * dimer * acceptor,
                 per_cycle=[move(1, dimer, associated), spend(1, acceptor)])
    detach = cycle(rate=dissociation * associated,
                   per_cycle=[move(1, associated, dimer), form(1, acceptor)])


dimer = cell.stock(cytosol, "extracellular_collagen_i_aldol", U)
acceptor = cell.stock(cytosol, "extracellular_collagen_i_glcgal_hyl", U)
associated = cell.stock(cytosol, "extracellular_collagen_i_aldol_adduct", U)
route = FibrilCondensation(aldehyde=aldehyde, dimer=dimer, acceptor=acceptor, associated=associated)
parts: tuple[Component, ...] = (route,)
# Compare free acceptor at fixed procollagen and variable pro-LOX.
# Add 2*(dimer + associated) to the BMP1 collagen balance. Bound plus
# free acceptor is separately fixed. No neighboring sites added by default.
start: dict[Stock, Quantity] = {dimer: 0 * U, acceptor: 0 * U, associated: 0 * U}
