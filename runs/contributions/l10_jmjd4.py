"""Cytosolic eRF1 hydroxylation competes with BBOX1 for 2-oxoglutarate.

A finite eRF1 pulse draws on the same carbon pool as carnitine synthesis.
Each oxidation leaves four carbons in succinate and one in CO2. Follow
carnitine and shuttle flux at matched inputs. Preserve the eRF1 cohort,
without assigning a numerical effect to termination of other messages.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend,
)
from runs import expression_sources
from runs.contributions.l03_bbox1 import gas, keto, succinate
from runs.contributions.l10_maoa import oxygen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ReleaseFactorHydroxylation(Component):
    source = (
        "Q9H9V9 GO:0106156 EXP 691485, cytosol TAS 691493. PMID 24486019 "
        "supports eRF1 C4 lysyl hydroxylation. Assume Fe(II)-loaded JMJD4 "
        "and one site per substrate. Choose 0.5/T fractional use at unit "
        "inputs as in BBOX1, with 2/T shared oxygen access including MAOA."
    )
    active: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(oxygen, capacity=limit * oxygen, grant=proportional)
    process = cycle(
        rate=activity * active * free * donor * oxygen,
        per_cycle=[move(1, free, modified), spend(1, oxygen), spend(1, donor),
                   form(1, acid), form(1, gas)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_jmjd4", U)
free = cell.stock(cytosol, "unmodified_erf1", U)
modified = cell.stock(cytosol, "hydroxylated_erf1", U)
reaction = ReleaseFactorHydroxylation(
    active=active, free=free, modified=modified, donor=keto, oxygen=oxygen, acid=succinate, gas=gas,
)
supply = synthesis(active, 0.05 * U / T, source="Assume steady production and metal loading.")
loss = degradation(active, 0.05 / T, source="Borrow synthetic BBOX1 mean lifetime of 20 T.")
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (reaction, supply, loss,
    SharedDraw(pool=modified).named("cytosol_hydroxylated_erf1_shared_draw"))
# Initially unmodified pulse with demand for one quarter of the starting 2-oxoglutarate.
start: dict[Stock, Quantity] = {active: 1 * U, free: 0.25 * U, modified: 0 * U}


# JMJD4 (UniProt Q9H9V9, RHEA:57156) supplies the cytosol pool read by
# ReleaseFactorHydroxylation.
# Delay cytosolic competence by one effective folding step. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "JMJD4", active, route="folding", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
