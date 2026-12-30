"""Matrix N-acetylglutamate production competes with citrate and tRNA synthesis.

At equal nonzero glutamate and acetyl-CoA inputs, compare citrate synthase
extent and EARS2 charging with and without NAGS activity. One acetyl unit
leaves the shared donor per product, returning its CoA to pyruvate oxidation.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs import expression_sources
from runs.contributions.l03_ears2 import glutamate
from runs.contributions.l03_pdk4 import acetyl_coa, coa
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GlutamateAcetylation(Component):
    source = (
        "R03 Q8N159 536698 (IDA), 536707 (matrix), RHEA:24292. "
        "PMID 7126172: purified human liver enzyme apparent Km 4.4 mM "
        "acetyl-CoA and 8.1 mM glutamate. Use the dilute limit for both "
        "substrates, with buffered protons and arginine, neglecting product "
        "inhibition over a small pulse. No conversion from U to mM."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    # Set half the citrate synthase turnover at matched unit inputs.
    # Allow one pool per T to serve competing demands before scaling.
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    ceiling = parameter(1 / T, nonnegative=True)
    acetyl_access = share(donor, capacity=ceiling * donor, grant=proportional)
    glutamate_access = share(amino, capacity=ceiling * amino, grant=proportional)
    acetylate = cycle(
        rate=activity * enzyme * donor * amino,
        per_cycle=[spend(1, donor), spend(1, amino), form(1, released), form(1, product)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_nags", U)
nag = cell.stock(matrix, "n_acetylglutamate", U)
transfer = GlutamateAcetylation(
    enzyme=active, donor=acetyl_coa, amino=glutamate, released=coa, product=nag,
)
supply = synthesis(active, 0.05 * U / T, source="Assume steady delivery of mature matrix NAGS.")
loss = degradation(active, 0.05 / T, source="Borrow the illustrative EARS2 lifetime of 20 T.")
parts: tuple[Component, ...] = (transfer, supply, loss)
# Synthetic unit enzyme cohort and no prior pulse product.
start: dict[Stock, Quantity] = {active: 1 * U, nag: 0 * U}


# NAGS (UniProt Q8N159, RHEA:24292) supplies the matrix pool read by GlutamateAcetylation.
# Reviewed human UniProtKB 2026_04 flags a transit peptide and matrix location. Assume
# shared TOM, TIM23-PAM and MPP delivery to the matrix. Direct one chain to the free pool
# before assembly of 2 copies. Only the assembled pool supplies activity.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "NAGS", active, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
