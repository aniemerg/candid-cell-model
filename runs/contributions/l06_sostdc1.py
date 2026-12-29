"""At equal BMP2 pulse vary free SOSTDC1 and follow l07_smad trimer formation.
Count BMP2 in bath and both complexes. One committed SMAD1 receives two
phosphates before entering the existing phospho-SMAD1 pool.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l03_acvr2a import smad1
from runs.contributions.l07_smad import smad1_p
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BmpCapture(Component):
    source = (
        "Q6X4U4 rows 497018-19 and 497024, PMID 15020244. Model BMP2 "
        "antagonism as mutually exclusive capture by extracellular SOSTDC1 "
        "or a competent receptor ensemble. Count ligand dimers and effective "
        "binding units, not molecular stoichiometry of the antagonist. "
        "Assume equal 1 U dissociation scales and 1 T dwell times, room "
        "for two unit requests per T. Closed surface and bath cohorts."
    )
    ligand: Stock = reads_amount(U)
    trap: Stock = reads_amount(U)
    trapped: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(ligand, capacity=ceiling * ligand, grant=proportional)
    capture = cycle(rate=association * ligand * trap,
                    per_cycle=[move(1, trap, trapped), spend(1, ligand)])
    escape = cycle(rate=release * trapped, per_cycle=[move(1, trapped, trap), form(1, ligand)])
    engage = cycle(rate=binding * ligand * surface,
                   per_cycle=[move(1, surface, active), spend(1, ligand)])
    detach = cycle(rate=release * active, per_cycle=[move(1, active, surface), form(1, ligand)])


class SmadActivation(Component):
    source = (
        "PMID 9136927 supports direct BMP receptor phosphorylation of "
        "SMAD1. Pool two transfers into one activation with two ATP, "
        "buffer receptor priming, omit dephosphorylation over this pulse. "
        "Assume one event per T at unit occupied, SMAD1 and ATP stocks."
    )
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    # Shared with the BMP9-ACVR2A route. Allow both unit requests per T.
    ceiling = parameter(2 / T, nonnegative=True)
    allocation = share(substrate, capacity=ceiling * substrate, grant=proportional)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    signal = cycle(rate=activity * active * substrate * atp,
                   per_cycle=[move(1, substrate, product), move(2, atp, adp)], publish_extent=True)


bmp2, antagonist, complex_bmp, free, bound = (
    cell.stock(cytosol, name, U) for name in (
        "bmp2_outside", "sostdc1_outside", "sostdc1_bmp2", "surface_bmp_receptor_units",
        "bmp2_receptor_units",
    )
)
competition = BmpCapture(ligand=bmp2, trap=antagonist, trapped=complex_bmp, surface=free, active=bound)
kinase = SmadActivation(active=bound, substrate=smad1, product=smad1_p, atp=atp_c, adp=adp_c).named("sostdc1_smadactivation")
parts: tuple[Component, ...] = (competition, kinase)
start: dict[Stock, Quantity] = {
    bmp2: 0 * U, antagonist: 0 * U, complex_bmp: 0 * U, free: 1 * U, bound: 0 * U,
}
