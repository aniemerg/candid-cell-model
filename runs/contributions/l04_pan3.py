"""PMID 24880343, fungal structure. Transfer the asymmetric 2 PAN3
to 1 PAN2 stoichiometry to the human cytosolic complex. Pool isoforms.
Assume preformed competent PAN3 dimers. Compare low and baseline
PAN3 dimer supply for ALDH2 80-A entry and AMP release after renewal.
Count each active enzyme as two PAN3 and one PAN2 until retirement.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l04_drosha import MicroprocessorAssembly
from runs.contributions.l04_pan2 import active
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import synthesis, degradation


class PanAssembly(MicroprocessorAssembly):
    source = (
        "Borrow stable nuclease-dimer association at 1/(U T). Initial "
        "0.25 U PAN2 and 0.4 U dimer replace prior 0.1 U/T assembly."
    )


pan2 = cell.stock(cytosol, "free_pan2", U)
pan3 = cell.stock(cytosol, "free_pan3_dimer", U)
# PAN2 (UniProt Q504Q3, GO:0000175) supplies the cytosol pool read by PanAssembly.
# Delay cytosolic competence by one effective folding step. Deliver one subunit per chain
# and leave partner requirements to the existing reaction.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "PAN2", pan2, 0.125 * U / T,
    source='Balance capture and free PAN2 loss.',
    route="folding", existing_message=True,
)
parts: tuple[Component, ...] = (
    PanAssembly(nuclease=pan2, dimer=pan3, active=active),
    Access(pool=pan2).named("pan2_access"),
    Access(pool=pan3).named("pan3_access"),
    *expression_birth.parts,
    synthesis(pan3, 0.14 * U / T, source="Balance capture and free PAN3 dimer loss."),
    degradation(pan2, 0.1 / T, source="Borrow assembled 10 T lifetime."),
    degradation(pan3, 0.1 / T, source="Borrow assembled 10 T lifetime."),
)
start: dict[Stock, Quantity] = {pan2: 0.25 * U, pan3: 0.4 * U}
start.update(expression_birth.start)
