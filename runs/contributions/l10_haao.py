"""MAR04228 RHEA:17954. Compare QPRT input and the ALDH8A1 NADH
response at fixed hydroxykynurenine while varying HAAO. Each opened
C7 ring consumes one O2 and yields one C7 semialdehyde. No direct
credit to quinolinate before its competition with ACMSD.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from cellmodel import move
from runs import expression_sources
from runs.contributions.l06_hydroxykynu import product
from runs.contributions.l10_aldh8a1 import acms
from runs.contributions.l10_maoa import oxygen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RingOpening(Component):
    source = (
        "P46952 PMID 7514594 recombinant human apparent Km about 2 µM "
        "at assumed 10 µM/U as in ACMSD. Count active Fe(II)-loaded "
        "sites. Assume unit oxygen midpoint and 2/T maximum so unit "
        "oxygen gives a saturated substrate flux near ACMSD's scale. "
        "Buffer proton release."
    )
    sites: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    turnover = parameter(2 / T, nonnegative=True)
    oxidize = cycle(
        rate=turnover * sites * substrate / (0.2 * U + substrate) * gas / (1 * U + gas),
        per_cycle=[move(1, substrate, opened), spend(1, gas)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_haao", U)
reaction = RingOpening(sites=active, substrate=product, gas=oxygen, opened=acms).named("haao_ringopening")
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.1 * U / T, source="Assume balanced maturation at 1 U active enzyme."),
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, }


# HAAO (UniProt P46952, RHEA:17953) supplies the cytosol pool read by RingOpening.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "HAAO", active, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
