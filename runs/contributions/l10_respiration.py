"""A finite respiratory pulse feeding matrix ADP phosphorylation.

Matrix indexes the matrix-associated inner membrane system here. Q is in
the membrane and cytochrome c faces the intermembrane space. Neither is a
soluble matrix metabolite. Gradient units count available proton equivalents,
not pH, voltage or free energy. Buffered matrix protons and water are implicit.
Assume preassembled active complexes stable during this pulse, no synthesis
or loss over 4 T. Stocks count catalytic capacity in U, not individual subunits.
All starts are synthetic. No pre-existing gradient or reduced cytochrome c in
this cohort. Forward-only encounter laws approximate the initially driven
regime without feedback, reverse flux, leak or transport costs. Coefficients
chosen for turnover on the order of one T at the initial pool scale.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l10_exchange import adp_m, atp_m
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class ComplexIII(Component):
    source = (
        "R03 CPX-560 Description and GO:0008121 (ECO:0000353 physical evidence). "
        "Borrow net 4 H+ equivalents per QH2 and two one-electron cyt c acceptors "
        "from Beard 2005 cardiac mitochondrial model, complex III balance, "
        "doi:10.1371/journal.pcbi.0010036. Lump sequential acceptor encounters "
        "as first order in available oxidized cyt c. No inferred binding ratio."
    )
    active: Stock = reads_amount(U)
    qh2: Stock = reads_amount(U)
    q: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    drive: Stock = reads_amount(U)
    activity = parameter(0.1 / (U * U * T), nonnegative=True)
    pump = cycle(
        rate=activity * active * qh2 * oxidized,
        per_cycle=[spend(1, qh2), spend(2, oxidized), form(1, q),
                   form(2, reduced), form(4, drive)],
        publish_extent=True,
    )


class ATPSynthase(Component):
    source = (
        "Watt et al. 2010 PMID 20847295, bovine mitochondrial rotor structure. "
        "Borrow inferred 8 H+ per rotation yielding 3 ATP for this human example. "
        "Count rotations, using linear dependence on each substrate and drive "
        "as a low-availability approximation, not elementary eight-body binding."
    )
    active: Stock = reads_amount(U)
    drive: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    activity = parameter(0.01 / (U * U * U * T), nonnegative=True)
    rotate = cycle(
        rate=activity * active * drive * adp * phosphate,
        per_cycle=[spend(8, drive), spend(3, adp), spend(3, phosphate), form(3, atp)],
        publish_extent=True,
    )


ubiquinol = cell.stock(matrix, "ubiquinol", U)
ubiquinone = cell.stock(matrix, "ubiquinone", U)
oxidized_c = cell.stock(matrix, "oxidized_cytochrome_c", U)
reduced_c = cell.stock(matrix, "reduced_cytochrome_c", U)
gradient = cell.stock(matrix, "proton_gradient_equivalents", U)
phosphate = cell.stock(matrix, "phosphate", U)
active_iii = cell.stock(matrix, "active_complex_iii", U)
active_v = cell.stock(matrix, "active_atp_synthase", U)

complex_iii = ComplexIII(active=active_iii, qh2=ubiquinol, q=ubiquinone,
                         oxidized=oxidized_c, reduced=reduced_c, drive=gradient)
synthase = ATPSynthase(active=active_v, drive=gradient, phosphate=phosphate,
                        adp=adp_m, atp=atp_m)
parts: tuple[Component, ...] = (complex_iii, synthase)
start: dict[Stock, Quantity] = {
    ubiquinol: 2 * U, ubiquinone: 1 * U, oxidized_c: 4 * U, reduced_c: 0 * U,
    gradient: 0 * U, phosphate: 3 * U, active_iii: 1 * U, active_v: 1 * U,
}
