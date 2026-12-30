"""Q9Y530 RHEA:57060. Nuclear deacetylation of soluble sirtuin product.

PMID 21849506 Table 1 human C6orf130 at 23 °C, apparent Km 182 µM
and maximum rate 0.31/s. Assume rapid isomer exchange, buffered water
and 100 µM/U as for MACROD2. Use local acetate capture by ACSS2 as
one limiting scenario while ADP-ribose exchanges with cytosolic ADPRM.
MACROD2 retains its immediate acetate export assumption. The partition
is illustrative and is not an established difference between enzymes.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l05_adprm import adpr
from runs.contributions.l07_sin3b import acetate
from runs.contributions.l07_sirt1 import acetyl_adpr
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class NuclearAcetateRelease(Component):
    source = (
        "Scale relative to the MACROD2 reference 0.12/s mapped to 1/T. "
        "Assume the two in vitro turnover measurements are comparable "
        "for the purpose of partitioning a fixed sirtuin product pulse."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    turnover = parameter((0.31 / 0.12) / T, nonnegative=True)
    hydrolyze = cycle(
        rate=turnover * enzyme * substrate / (1.82 * U + substrate),
        per_cycle=[move(1, substrate, product), form(1, acid)],
        publish_extent=True,
    )


active = cell.stock(nucleus, "active_oard1", U)
reaction = NuclearAcetateRelease(enzyme=active, substrate=acetyl_adpr, product=adpr, acid=acetate)
parts: tuple[Component, ...] = (
    reaction, Access(pool=acetyl_adpr).named("acetyl_adpr_access"),
    synthesis(active, 0.05 * U / T, source="Assume matched nuclear supply with MACROD2."),
    degradation(active, 0.05 / T, source="Borrow MACROD2 mean lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U}


# OARD1 (UniProt Q9Y530, RHEA:57060) supplies the nucleus pool read by
# NuclearAcetateRelease.
# Combine folding and nuclear delivery into one effective transit. Count each completed
# chain once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "OARD1", active, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
