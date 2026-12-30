"""Q9H2U2 RHEA:24576 PMID 27523597. Matrix inorganic
diphosphate from aminoacylation, lipid activation and RNA
synthesis returns to the phosphate pool used by complex V.
Keep cytosolic pyrophosphatases separate.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l03_pdpr import mg
from runs.contributions.l03_rars2 import ppi
from runs.contributions.l10_respiration import phosphate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PyrophosphateHydrolysis(Component):
    source = (
        "Assume rapid nondepleting Mg binding with one effective "
        "midpoint at 1 mM under PDPR local scaling. Treat PPi "
        "below saturation, one T clearance at unit enzyme and "
        "saturating Mg. Buffer water and protons."
    )
    enzyme: Stock = reads_amount(U)
    metal: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    split = cycle(
        rate=activity * enzyme * substrate * metal / (1 * U + metal),
        per_cycle=[spend(1, substrate), form(2, product)], publish_extent=True,
    )


active = cell.stock(matrix, "active_ppa2", U)
route = PyrophosphateHydrolysis(enzyme=active, metal=mg, substrate=ppi, product=phosphate).named("ppa2_pyrophosphatehydrolysis")
# PMID 29449567 data 2 row 3546 primary human nondividing
# hepatocytes. Use mean of 127.455 and 129.999 h for mature
# site turnover at local 10 min/T.
loss = 0.693147 / (128.727 * 6 * T)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, loss * (1 * U), source="Balance unit matrix activity."),
    degradation(active, loss, source="Hepatocyte half-life proxy above."),
)
# Compare ATP synthase with equal YARS2 supply at limiting Pi.
# Two times PPi plus Pi is conserved by PPA2 alone.
start: dict[Stock, Quantity] = {active: 1 * U}


# PPA2 (UniProt Q9H2U2, RHEA:24576) supplies the matrix pool read by
# PyrophosphateHydrolysis.
# Reviewed human UniProtKB 2026_04 flags a transit peptide and mitochondrial location.
# Assume shared TOM, TIM23-PAM and MPP delivery to the matrix. Direct one chain to the free
# pool before assembly of 2 copies. Only the assembled pool supplies activity.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "PPA2", active, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
