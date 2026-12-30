"""Deliver a double-dihydrouridine cohort to existing YARS1 charging.

Q6P1R4 GO:0102262 IDA 488820 and GO:0102263. Human tRNA-Tyr
reconstitution (PMID 39354220) supports reduction at positions 16
and 17 with NADPH. Choose the reductive direction despite the inverse
GO definition. Count one NADPH per site. NADH substitution is omitted,
enzyme flavin is retained and protons buffered.

Resolve only the number of reduced sites. Assume two equivalent first
opportunities and one remaining second opportunity. Supply a separate
nascent cohort and release it to the common free carrier pool after both
steps. This defines a mature subset without asserting unmodified carriers
cannot charge or assigning an elongation advantage. Borrow DTD1 abundance
and turnover. Assume 1/T per site at 0.25 U enzyme and 1 U NADPH.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l05_dtd1 as tyr, l05_txnrd1 as redox
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Dihydrouridine(Component):
    source = "Q6P1R4. One oxidized cofactor for each reduced uridine."
    enzyme: Stock = reads_amount(U)
    initial: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(4 / (U * U * T), nonnegative=True)
    first = cycle(
        rate=activity * enzyme * donor * initial * 2,
        per_cycle=[spend(1, initial), spend(1, donor), form(1, spent), form(1, single)],
        publish_extent=True,
    )
    second = cycle(
        rate=activity * enzyme * donor * single,
        per_cycle=[spend(1, single), spend(1, donor), form(1, spent), form(1, mature)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_dus1l", U)
initial = cell.stock(cytosol, "tyr_trna_before_d16_d17", U)
single = cell.stock(cytosol, "tyr_trna_one_d16_d17", U)
reaction = Dihydrouridine(
    enzyme=active, initial=initial, single=single, mature=tyr.free,
    donor=redox.nadph, spent=redox.nadp,
)
# Newly supplied DUS1L must acquire FMN before catalysis.
# The initial competent amount already includes its ligand. bl_cof_dus1l
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import cytosol as dus1l_location
from runs.nuclear_inventory import cell as dus1l_inventory
from runs.contributions.l09_turnover import Access as dus1l_access
dus1l_unloaded = dus1l_inventory.stock(dus1l_location, "dus1l_unloaded", U)
dus1l_retirement = 0.1 / T

parts: tuple[Component, ...] = (
    reaction,
    synthesis(dus1l_unloaded, 0.025 * U / T, source="Assume steady active DUS1L supply."),
    degradation(dus1l_unloaded, dus1l_retirement, source="Assume 10 T lifetime like DTD1."),
)
# Optional nascent pulse, preserving the original supplied D-Tyr cohort.
start: dict[Stock, Quantity] = {active: 0.25 * U, initial: 0 * U, single: 0 * U}
start[dus1l_unloaded] = 0 * U
parts = (*parts,
    dus1l_access(pool=dus1l_unloaded).named("bl_dus1l_unloaded_access"),
    dus1l_access(pool=active).named("bl_dus1l_competent_access"),
)
