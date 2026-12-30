"""Q8N0Z8 RHEA:22376. PMID 41136621 Fig 3 and Discussion identify
human mitochondrial tRNA-Phe position 39 as a PUSL1 target.
Model the optional structural Phe cohort of the large subunit
(Rorbach et al., PNAS 2016, human mitoribosome plasticity).
Do not replace basal structural Val or consume charged Phe tRNA.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l06_mterf4 import immature
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class StructuralPhe(Component):
    source = (
        "Assume 1 T isomerization and capture at unit concentrations. "
        "Allow capture of unmodified RNA at half rate as a sensitivity "
        "case. No measured assembly advantage inferred. Each scaffold "
        "contains one 16S and lacks only structural tRNA for this step."
    )
    enzyme: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    joining = parameter(1 / (U * T), nonnegative=True)
    relative = parameter(0.5, nonnegative=True)
    modify = cycle(rate=activity * enzyme * bare, per_cycle=[move(1, bare, marked)],
                   publish_extent=True)
    capture = cycle(rate=joining * marked * scaffold,
                    per_cycle=[spend(1, marked), move(1, scaffold, particle)], publish_extent=True)
    bypass = cycle(rate=relative * joining * bare * scaffold,
                   per_cycle=[spend(1, bare), move(1, scaffold, particle)], publish_extent=True)


active, bare, marked, scaffold = (
    cell.stock(matrix, name, U) for name in (
        "active_pusl1", "structural_mt_phe_u39", "structural_mt_phe_psi39",
        "pre_lsu_without_structural_trna",
    )
)
route = StructuralPhe(enzyme=active, bare=bare, marked=marked, scaffold=scaffold, particle=immature)
parts: tuple[Component, ...] = (
    route, Access(pool=bare).named("structural_phe_access"),
    Access(pool=scaffold).named("structural_trna_slot_access"),
    synthesis(active, 0.05 * U / T, source="Balance one U matrix enzyme."),
    degradation(active, 0.05 / T, source="Borrow TRMT61B lifetime of 20 T."),
)
# Replace immature with scaffold at fixed 16S amount. Compare MTERF4
# input. Free Phe plus both capture extents counts the original pulse.
start: dict[Stock, Quantity] = {active: 1 * U, bare: 0 * U, marked: 0 * U, scaffold: 0 * U}


# PUSL1 (UniProt Q8N0Z8, GO:0160147) supplies the matrix pool read by StructuralPhe.
# Combine matrix entry and maturation into one effective transit. Count each completed chain
# once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "PUSL1", active, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
