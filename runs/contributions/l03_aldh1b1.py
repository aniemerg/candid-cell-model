"""MAR08357 RHEA:25295. P30837, PMID 20616185, human mitochondrial
ALDH1B1 acetaldehyde apparent Km 55 micromolar and NAD+ preference.
Choose the chemically explicit matrix ETNPPL cohort only. Preserve
the separate generic aldehyde pulse assigned to ALDH2.
"""

from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l03_etnppl import aldehyde, acetate, nad, nadh
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AcetaldehydeClearance(Component):
    source = (
        "Borrow ETNPPL local 1 mM per U, so Km becomes 0.055 U. "
        "Use illustrative 0.4/T per site at saturated acetaldehyde "
        "and unit NAD with dilute NAD dependence. Assume assembled "
        "ALDH1B1 sites with buffered water and protons."
    )
    enzyme: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    k = parameter(0.4 / (U * T), nonnegative=True)
    convert = cycle(rate=k * enzyme * oxidized * aldehyde / (0.055 * U + aldehyde),
                    per_cycle=[move(1, aldehyde, acid), move(1, oxidized, reduced)], publish_extent=True)


active = cell.stock(matrix, "active_aldh1b1_sites", U)
route = AcetaldehydeClearance(enzyme=active, aldehyde=aldehyde, acid=acetate, oxidized=nad, reduced=nadh)
# PMID 29449567 Data 2 row 181, nondividing hepatocyte half-lives
# in hours. Borrow whole-protein lifetime using local 10 min/T.
loss = 0.693147 / (((144.901 + 146.898) / 2) * 6 * T)
# ALDH1B1 forms a 4-chain enzyme. Mature ALDH1B1 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
aldh1b1_assembly = homomer(
    "ALDH1B1", matrix, active, ((1, 1, 2), (2, 2, 4)),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB P30837 (ALDH1B1), RHEA:16185. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    route, Access(pool=aldehyde).named("matrix_acetaldehyde_access"),
    synthesis(aldh1b1_assembly.chain, 0 * U / T, source="Optional assembled ALDH1B1 cohort."),
    degradation(active, loss, source="Hepatocyte half-life proxy."),
)
# At equal ALDH2 and ETNPPL supply vary ALDH1B1. Each route gives
# one NADH and one C2 acetate available to matrix ACSS1.
start: dict[Stock, Quantity] = {active: 0 * U}


# ALDH1B1 delivery ends at free chains. Assembly controls catalytic competence.
expression_birth = expression_sources.replace_supply(
    parts, "ALDH1B1", aldh1b1_assembly.chain, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
parts = (*parts, *aldh1b1_assembly.parts)
start.update(aldh1b1_assembly.start)
