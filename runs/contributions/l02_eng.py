"""P17813. Optional endothelial BMP9 pulse. PMID 22347366 supports
distinct ALK1 and ENG sites. Saito et al. 2017 Structural Basis of the
Human Endoglin-BMP9 Interaction supports dimer capture and overlapping
type II receptor interface. Let ENG release expose this interface before
ActRIIB binding. Match l08_acvrl1 PDB 4FAO paired receptor units.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_acvrl1 import poised
from runs.contributions.l12_mstn import two
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BmpPresentation(Component):
    source = (
        "Assume independent 1/(U T) captures as for MSTN and 2 T ENG "
        "residence. Neglect loss of bound ALK1 during assembly. Retain "
        "direct ALK1 docking. Assume no net cooperativity or kinetic boost."
    )
    ligand: Stock = reads_amount(U)
    eng: Stock = reads_amount(U)
    alk: Stock = reads_amount(U)
    type_two: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    presented: Stock = reads_amount(U)
    accessible: Stock = reads_amount(U)
    poised: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    ligand_access = share(ligand, capacity=limit * ligand, grant=proportional)
    eng_access = share(eng, capacity=limit * eng, grant=proportional)
    alk_access = share(alk, capacity=limit * alk, grant=proportional)
    two_access = share(type_two, capacity=limit * type_two, grant=proportional)
    held_access = share(held, capacity=limit * held, grant=proportional)
    site_access = share(accessible, capacity=limit * accessible, grant=proportional)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    capture = cycle(rate=bind * ligand * eng, per_cycle=[move(1, ligand, held), spend(1, eng)])
    detach = cycle(rate=off * held, per_cycle=[move(1, held, ligand), form(1, eng)])
    direct = cycle(rate=bind * ligand * alk, per_cycle=[move(1, ligand, accessible), spend(1, alk)])
    present = cycle(rate=bind * held * alk, per_cycle=[move(1, held, presented), spend(1, alk)])
    rebind = cycle(rate=bind * accessible * eng,
                   per_cycle=[move(1, accessible, presented), spend(1, eng)])
    release = cycle(rate=off * presented, per_cycle=[move(1, presented, accessible), form(1, eng)])
    complete = cycle(rate=bind * accessible * type_two,
                     per_cycle=[move(1, accessible, poised), spend(1, type_two)], publish_extent=True)


ligand, eng, alk, held, presented, accessible = states = tuple(
    cell.stock(cytosol, label, U) for label in (
        "external_bmp9_dimer", "surface_eng_dimer", "surface_alk1_pairs",
        "eng_bmp9", "eng_bmp9_alk1", "bmp9_alk1",
    )
)
parts: tuple[Component, ...] = (
    BmpPresentation(ligand=ligand, eng=eng, alk=alk, type_two=two, held=held,
                    presented=presented, accessible=accessible, poised=poised),
)
# Compare SMAD1 activation with fixed type II and increasing ENG.
# ENG plus held plus presented is fixed. Each completed complex
# retains two ActRIIB until retirement in l08_acvrl1.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
