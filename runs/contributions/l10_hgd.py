"""MAR06772 product fate in a hepatic cohort. At matched TAT and HPD,
vary HGD with active GSTZ1 and FAH. Each opened C8 gives one C4
fumarate and one C4 acetoacetate for AACS after isomerization and
hydrolysis. Count a second O2 after the HPD step, no extra CO2.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from cellmodel import move
from runs.bridge_supply import assemble_supply
from runs.contributions.l05_hpd import acid, oxygen
from runs.contributions.l06_fah import maleyl
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HomogentisateCleavage(Component):
    source = (
        "PMC1134795 purified human Fe(II)-HGD ordered ternary model. "
        "Borrow substrate Kd 20.8 µM, Km 28.6 µM, oxygen Km 1240 µM "
        "at assumed local 100 µM/U. Count competent sites in assembled "
        "enzyme. Use HPD maximal 2/T without converting in vitro 216/s "
        "or transferring assay pH to cytosol. Neglect iron loss."
    )
    sites: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    turnover = parameter(2 / T, nonnegative=True)
    _denom = (0.208 * U + substrate) * (12.4 * U) + (0.286 * U + substrate) * oxygen
    cleave = cycle(rate=turnover * sites * substrate * oxygen / _denom,
                   per_cycle=[move(1, substrate, opened), spend(1, oxygen)], publish_extent=True)


active = cell.stock(cytosol, "active_hgd_sites", U)
reaction = HomogentisateCleavage(sites=active, substrate=acid, oxygen=oxygen, opened=maleyl)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0 * U / T, source="Optional active pulse without replenishment."),
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U, }


# Human HGD, UniProtKB 2026_04 Q93099. Release one free cytosolic chain per translation
# completion.
# UniProtKB Q93099, RHEA:15449, reviewed subunit annotation, PMID 10876237.
# The reported organization contains 2 groups of 3 chains.
# Count 6 mature chain equivalents per completed particle. The original mature start is
# preassembled. Steps, rates and the relative yield are assumed.
hgd_assembly, expression_birth = assemble_supply(
    parts, "HGD", active, cytosol, ((1, 1, 2), (1, 2, 3), (3, 3, 6)),
    route="rapid", existing_message=True, shared=False,
    association=1 / (U * T), dissociation=0.05 / T,
    occupancy=2 / U, loss=0.025 / T,
    source="HGD precursor loss is illustrative. UniProtKB Q93099 supports the assembly.",
)
parts = expression_birth.parts
start.update(expression_birth.start)
