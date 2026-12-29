"""Conditional brain glycogen phosphorylase in the unphosphorylated state.

P11216 RHEA:41732. Human bGP assayed with saturating glycogen across
0-3 mM AMP (PMID 27402852, Fig 1g) supports noncooperative activation.
Follow PLP-loaded PYGB dimers in a brain-like pulse without the generic
phosphorylase cohort or hepatic PYGL. Hold phosphorylation state fixed.
AMP from adenylate exchange changes G1P availability to PGM1 without
net AMP use. Each glucosyl unit and Pi consumed yield one G1P.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l05_ppp1r3e import g1p
from runs.contributions.l10_glycogen import glycogen
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BrainPhosphorolysis(Component):
    source = (
        "Assume 0.1 mM midpoint at 100 micromolar/U as a sensitivity "
        "scale within the assay range. Use accessible linear residues "
        "and the PYGM dilute rate scale of 1/T at unit kinase-free "
        "phosphorylase and Pi with saturating AMP."
    )
    enzyme: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    residues: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    midpoint = parameter(1 * U, within=(0.001, 1000))
    shorten = cycle(
        rate=activity * enzyme * signal / (signal + midpoint) * residues * pi,
        per_cycle=[spend(1, residues), spend(1, pi), form(1, product)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "brain_pygb_b_dimer", U)
parts: tuple[Component, ...] = (
    BrainPhosphorolysis(enzyme=active, signal=amp, residues=glycogen, pi=phosphate_c, product=g1p),
    synthesis(active, 0 * U / T, source="Optional PYGB-positive pulse."),
    degradation(active, 0.05 / T, source="Borrow PYGL illustrative lifetime 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
