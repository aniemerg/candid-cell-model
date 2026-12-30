"""A matrix disulfide load can change cytosolic glutathione demand.

R03 Q9NS18 rows 711044–45 (IDA), GO:0015035. PMID 15347644 supports
reversible mitochondrial protein thiol exchange mediated by GLRX2.
Consider the reducing direction during a GSH pulse, starting with one
accessible intraprotein bond per tracer. Exclude mixed disulfides, reverse
oxidation and GSSG recycling. Count catalytically available GLRX2 only.

GP-Q9Y4W6-0030163. PMID 37917749 (Liu, Birsoy and colleagues 2023,
Science, abstract read) names the protease that this module left
implicit: under physiological conditions SLC25A39 is rapidly degraded
by AFG3L2, and depleting glutathione dissociates AFG3L2 from SLC25A39,
raising mitochondrial GSH uptake. Carrier retirement now scales with
the free AFG3L2 homohexamers of l03_afg3l2, so GSH homeostasis
competes for the same protease as MRPL32 maturation, orphan chain
capture and ND1 clearance, and losing AFG3L2 raises matrix GSH.
"""
from cellmodel import (
    Component, Flow, Quantity, Stock, T, U, control, cycle, flow, form, parameter,
    reads_amount, reads_flow, spend,
)
from runs import expression_sources
from runs.contributions.l03_afg3l2 import active as protease
from runs.contributions.l06_cth import gsh
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixSupply(Component):
    source = (
        "doi:10.1038/s41586-021-04025-w, mammalian GSH uptake. Assume "
        "SLC25A39-dependent forward import with a permeable outer membrane. "
        "PMC11322872 summarizes GSH-dependent turnover (~15 min half-life "
        "under replete conditions). Borrow direction alone. Assume loss "
        "doubles at 1 U matrix GSH. PMID 37917749 gives the protease and "
        "the direction of its glutathione dependence, no rate: write the "
        "protease term as 2 * hexamers / (1 U + hexamers), which is 1 at "
        "the 1 U resting homohexamer pool of l03_afg3l2, so this leaves "
        "the earlier behaviour unchanged there, falls toward zero as the "
        "protease is lost and saturates at twice the reference."
    )
    cyt: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    retirement: Flow = reads_flow(U / T)
    protease: Stock = reads_amount(U)
    uptake = parameter(0.5 / (U * T), nonnegative=True)
    sensitivity = parameter(1 / U, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    deliver = flow(source=cyt, target=reduced, rate=uptake * cyt * carrier, publish_total=True)
    feedback = control(
        target=retirement,
        replace=retirement.baseline * (1 + sensitivity * reduced)
                * 2 * protease / (half + protease),
    )


class MatrixRepair(Component):
    source = (
        "Q9NS18. Two GSH contribute one reducing pair. Use an effective "
        "first-order GSH dependence assuming rapid second transfer. Choose "
        "a 1/T hazard at 1 U enzyme and 2 U GSH to resolve repair within 4 T."
    )
    active: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    damaged: Stock = reads_amount(U)
    repaired: Stock = reads_amount(U)
    rate_constant = parameter(0.5 / (U * U * T), nonnegative=True)
    repair = cycle(
        rate=rate_constant * active * reduced * damaged,
        per_cycle=[spend(2, reduced), spend(1, damaged), form(1, oxidized), form(1, repaired)],
        publish_extent=True,
    )


carrier = cell.stock(matrix, "slc25a39", U)
enzyme = cell.stock(matrix, "active_glrx2", U)
reduced = cell.stock(matrix, "gsh", U)
oxidized = cell.stock(matrix, "gssg", U)
damaged = cell.stock(matrix, "protein_disulfides", U)
repaired = cell.stock(matrix, "protein_dithiols", U)
loss = degradation(carrier, 0.5 / T, source="Assume 2 T mean lifetime without matrix GSH.")
transport = MatrixSupply(cyt=gsh, reduced=reduced, carrier=carrier, retirement=loss.degrade,
                         protease=protease)
repair = MatrixRepair(active=enzyme, reduced=reduced, oxidized=oxidized,
                      damaged=damaged, repaired=repaired)
parts: tuple[Component, ...] = (
    transport, repair, loss,
    synthesis(carrier, 0.5 * U / T, source="Synthetic insertion maintaining 1 U without GSH."),
    synthesis(enzyme, 0.1 * U / T, source="Effective active GLRX2 delivery to matrix."),
    degradation(enzyme, 0.1 / T, source="Longer assumed enzyme lifetime of 10 T."),
)
# Follow an initially empty matrix tracer cohort. Compare a cytosolic GSH
# pulse with and without added disulfides. Imported GSH equals reduced plus
# twice oxidized. Cytosolic import competes with l06_oplah cleavage.
start: dict[Stock, Quantity] = {
    carrier: 1 * U, enzyme: 1 * U, reduced: 0 * U, oxidized: 0 * U, damaged: 0 * U, repaired: 0 * U,
}


# GLRX2 (UniProt Q9NS18) supplies the matrix pool read by MatrixRepair.
# Import the chain before a separate matrix maturation step. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "GLRX2", enzyme, route="matrix_folding", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
