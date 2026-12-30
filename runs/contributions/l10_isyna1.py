"""Q9NPH2 RHEA:10716. One glucose 6-P yields one myo-inositol ring.

PMID 15024000 recombinant human synthase optimum pH 8, 37 °C.
Use reported glucose 6-P Km 0.57 mM and NAD+ Km 8 µM at assumed
100 µM/U. NAD+ is internally recycled over cyclization. Buffer cations
and water. Keep 1D-myo-inositol 3-phosphate (L-1-phosphate) distinct
from the BPNT1-derived 4-phosphate. Both feed free inositol for CDIPT.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_impa1 import impa1, inositol
from runs.contributions.l06_ldh4 import nad
from runs.contributions.l10_agl import g6p
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class InositolProduction(Component):
    source = (
        "Assume 1/T synthase turnover and independent NAD occupancy. "
        "Borrow l05_impa1 low-load hydrolysis rate for the L-1 isomer. "
        "One phosphate returns per free inositol molecule."
    )
    synthase: Stock = reads_amount(U)
    phosphatase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    cofactor: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    cyclize = cycle(
        rate=turnover * synthase * substrate / (5.7 * U + substrate)
        * cofactor / (0.08 * U + cofactor),
        per_cycle=[move(1, substrate, intermediate)],
        publish_extent=True,
    )
    release = cycle(
        rate=hydrolysis * phosphatase * intermediate,
        per_cycle=[move(1, intermediate, product), form(1, pi)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_isyna1", U)
mono = cell.stock(cytosol, "myo_inositol_3_phosphate", U)
route = InositolProduction(
    synthase=active, phosphatase=impa1, substrate=g6p, cofactor=nad,
    intermediate=mono, product=inositol, pi=phosphate_c,
)
# ISYNA1 (UniProt Q9NPH2, RHEA:10716) supplies the cytosol pool read by InositolProduction.
# Assume effective cytosolic competence at chain release. Assume one available site per
# mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "ISYNA1", active, 0.1 * U / T,
    source='Assume balanced delivery at 1 U as for IMPA1.',
    route="rapid", existing_message=True,
)
parts: tuple[Component, ...] = (
    route,
    *expression_birth.parts,
    degradation(active, 0.1 / T, source="Borrow IMPA1 mean lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, mono: 0 * U}
start.update(expression_birth.start)
