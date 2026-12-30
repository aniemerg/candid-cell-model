"""Q96BW5 RHEA:81107. PMID 39112712 Fig 2a, purified recombinant
mouse PTER: hydrolytic N-acetyltaurine Km 430 micromolar. Borrow
0.43 U for human cytosolic enzyme at assumed 1 mM/U. Restrict to an
initial conjugate pulse with acetate and taurine well below the reverse
substrate scales. Count one taurine in free or conjugated form and
one acetyl unit before DIP2A recapture. No matrix transfer assumed.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs.contributions.l02_csad import product as taurine
from runs.contributions.l06_acy1 import acetate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class TaurineRelease(Component):
    source = (
        "Assume 1/T maximum per active site on the CSAD pathway "
        "timescale. Water buffered. No conversion of mouse turnover "
        "in seconds to model time."
    )
    enzyme: Stock = reads_amount(U)
    conjugate: Stock = reads_amount(U)
    taurine: Stock = reads_amount(U)
    acetate: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(0.43 * U, within=(0.001, 1000))
    hydrolyze = cycle(
        rate=turnover * enzyme * conjugate / (half + conjugate),
        per_cycle=[spend(1, conjugate), form(1, taurine), form(1, acetate)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_pter", U)
conjugate = cell.stock(cytosol, "n_acetyltaurine", U)
reaction = TaurineRelease(enzyme=active, conjugate=conjugate, taurine=taurine, acetate=acetate)
# PTER (UniProt Q96BW5, RHEA:81107) supplies the cytosol pool read by TaurineRelease.
# Assume effective cytosolic competence at chain release. Assume one available site per
# mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "PTER", active, 0.1 * U / T,
    source='Assume balanced maturation at 1 U active enzyme.',
    route="rapid", existing_message=True,
)
parts: tuple[Component, ...] = (
    reaction,
    *expression_birth.parts,
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, conjugate: 0 * U}
start.update(expression_birth.start)
