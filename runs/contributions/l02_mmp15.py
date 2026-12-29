"""R-HSA-2473596. Separate direct MMP15 action and MMP2 recruitment.

PMID 16825197 reports weak collagen I cleavage by surface MT2-MMP
and collagen-associated enhancement of first pro-MMP2 processing
without TIMP2. Use extracellular substrate at the cell surface.
The conditional second cleavage is an effective conversion in a
permissive soluble background, not assigned to MMP15. Track both
prodomain pieces separately. Use gelatinase A on denatured material
only in this window (doi:10.1016/S0014-5793(01)02723-5).
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l01_pcolce2 import collagen
from runs.contributions.l02_mmp14 import fragments
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixGelatinaseSupply(Component):
    source = (
        "Use 1/5 of MMP14 occupied turnover as direct unit hazard. "
        "Assume twofold maximal enhancement at saturating collagen "
        "with DDR1 1 U half-response. Illustrative 2 T maturation "
        "steps and denaturation. Unit gelatinase activity at 1 U. "
        "Water and metals buffered. No TIMP-independent inference "
        "for other membrane enzymes."
    )
    surface: Stock = reads_amount(U)
    matrix: Stock = reads_amount(U)
    fragments: Stock = reads_amount(U)
    gelatin: Stock = reads_amount(U)
    peptides: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    direct = parameter(0.04 / (U * T), nonnegative=True)
    first_step = parameter(0.5 / (U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    final_step = parameter(0.5 / T, nonnegative=True)
    unfold = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    cleave = flow(source=matrix, target=fragments, rate=direct * surface * matrix, publish_total=True)
    expose = flow(source=fragments, target=gelatin, rate=unfold * fragments)
    initiate = cycle(rate=first_step * surface * precursor * (1 + matrix / (half + matrix)),
                     per_cycle=[move(1, precursor, intermediate), form(1, first)], publish_extent=True)
    finish = cycle(rate=final_step * intermediate,
                   per_cycle=[move(1, intermediate, active), form(1, second)], publish_extent=True)
    digest = flow(source=gelatin, target=peptides, rate=activity * active * gelatin, publish_total=True)


surface, precursor, intermediate, active, first, second, gelatin, peptides = states = tuple(
    cell.stock(cytosol, label, U) for label in (
        "surface_active_mmp15", "extracellular_pro_mmp2", "extracellular_intermediate_mmp2",
        "extracellular_active_mmp2", "mmp2_prodomain_first", "mmp2_prodomain_second",
        "matrix_type_i_gelatin_sets", "matrix_type_i_peptide_sets",
    )
)
route = MatrixGelatinaseSupply(surface=surface, matrix=collagen, fragments=fragments,
                               gelatin=gelatin, peptides=peptides, precursor=precursor,
                               intermediate=intermediate, active=active, first=first, second=second)
parts: tuple[Component, ...] = (
    route,
    synthesis(surface, 0 * U / T, source="Optional processed MMP15 surface pulse."),
    synthesis(precursor, 0 * U / T, source="Optional secreted pro-MMP2 pulse."),
    degradation(surface, 0.05 / T, source="Match MMP14 turnover."),
    degradation(active, 0.05 / T, source="Match MMP1 turnover after activation."),
)
# At matched MMP14 and pro-MMP2 vary MMP15. Compare intact collagen
# remaining for LOX and gelatin processing. Count fragments, gelatin
# and peptide sets once per backbone. First minus second prodomain
# pieces reports intermediate accumulation from a precursor-only pulse.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
