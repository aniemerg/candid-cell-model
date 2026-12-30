"""Matrix N-acetylglutamate production competes with citrate and tRNA synthesis.

At equal nonzero glutamate and acetyl-CoA inputs, compare citrate synthase
extent and EARS2 charging with and without NAGS activity. One acetyl unit
leaves the shared donor per product, returning its CoA to pyruvate oxidation.

Q8N159, PMIDs 12459178 and 23894642.
Use the free L-arginine available to mitochondrial tRNA charging.
Activation of NAGS does not transfer its nitrogen or consume it.
The two substrates still limit N-acetylglutamate production.
Assume a linear weight, 1 U midpoint and up to 2-fold
activation over basal turnover. No subunit count follows from this
response shape.
Regulatory binding is rapid. Neglect sequestration of the signal.
The original enzyme inventory and reaction balances are retained.
"""
from runs.contributions.l03_rars2 import arginine as feedback_arginine
from runs.oligomerization import homomer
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
        "Q8N159, PMIDs 12459178 and 23894642. Assume rapid regulatory occupancy. "
        "R03 Q8N159 536698 (IDA), 536707 (matrix), RHEA:24292. "
        "PMID 7126172: purified human liver enzyme apparent Km 4.4 mM "
        "acetyl-CoA and 8.1 mM glutamate. Use the dilute limit for both "
        "substrates, with buffered protons, neglecting product "
        "inhibition over a small pulse. No conversion from U to mM."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    # Set half the citrate synthase turnover at matched unit inputs.
    # Allow one pool per T to serve competing demands before scaling.
    arginine: Stock = reads_amount(U)
    signal_half = parameter(1 * U, within=(0.0001, 1000))
    maximum_gain = parameter(2, within=(1, 100))
    _signal = arginine / signal_half
    _weight = _signal
    _response = (1 + maximum_gain * _weight) / (1 + _weight)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    ceiling = parameter(1 / T, nonnegative=True)
    acetyl_access = share(donor, capacity=ceiling * donor, grant=proportional)
    glutamate_access = share(amino, capacity=ceiling * amino, grant=proportional)
    acetylate = cycle(
        rate=activity * _response * enzyme * donor * amino,
        per_cycle=[spend(1, donor), spend(1, amino), form(1, released), form(1, product)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_nags", U)
nag = cell.stock(matrix, "n_acetylglutamate", U)
transfer = GlutamateAcetylation(
    arginine=feedback_arginine,
    enzyme=active,
    donor=acetyl_coa,
    amino=glutamate,
    released=coa,
    product=nag,
)
# NAGS forms a 2-chain enzyme. Mature NAGS counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
nags_assembly = homomer(
    "NAGS", matrix, active, ((1, 1, 2),),
    particles=False, association=0.5 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.025 / T,
    source=("UniProtKB Q8N159 (NAGS), RHEA:24292. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
supply = synthesis(nags_assembly.chain, 0.05 * U / T, source="Assume steady delivery of mature matrix NAGS.")
loss = degradation(active, 0.05 / T, source="Borrow the illustrative EARS2 lifetime of 20 T.")
parts: tuple[Component, ...] = (transfer, supply, loss)
# Synthetic unit enzyme cohort and no prior pulse product.
start: dict[Stock, Quantity] = {active: 1 * U, nag: 0 * U}


# NAGS delivery ends at free chains. Assembly controls catalytic competence.
expression_birth = expression_sources.replace_supply(
    parts, "NAGS", nags_assembly.chain, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
parts = (*parts, *nags_assembly.parts)
start.update(nags_assembly.start)
