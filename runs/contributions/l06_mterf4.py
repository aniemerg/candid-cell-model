"""Immature matrix large subunits counted as 16S rRNA equivalents.

Amounts (U) and times (T) are illustrative. A persistent MTERF4 message
competes for the same cytosolic starts as MRPS10. Assume each imported
MTERF4 finds NSUN4 and SAM in excess (CPX-885 Identifiers, one each).
Count MTERF4 equivalents through dimer recycling. NSUN4's separate 12S
activity is outside this cohort.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs import protein_turnover as turnover
from runs import expression_sources
from runs.contributions import translation as tr
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell


class Exposure(Component):
    source = (
        "R03 CPX-885 Description and PMID 34135318 Fig 2, human mt-LSU "
        "cryo-EM. MTERF4-NSUN4 holds immature 16S open for MRM2. "
        "Borrow the model MRPS10 import rate (0.7/T), lumping import "
        "and dimer formation. Assume binding on a similar timescale at "
        "1 U precursor and protection from loss during occupancy."
    )
    precursor: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    immature: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    uptake = parameter(0.7 / T, nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(3 / T, nonnegative=True)
    budget = share(dimer, capacity=ceiling * dimer, grant=proportional)
    deliver = flow(source=precursor, target=dimer, rate=uptake * precursor)
    bind = cycle(
        rate=binding * immature * dimer,
        per_cycle=[spend(1, immature), spend(1, dimer), form(1, exposed)],
    )


class LargeSubunitMaturation(Component):
    source = (
        "doi:10.1038/s41467-022-28503-5 Fig 6, human cell complementation "
        "and RNA LC-MS. Catalytically inactive MRM2 supports translation "
        "without U3039 methylation. Separate modification from the "
        "structural requirement for MRM2. Assume equal exit rates for "
        "both forms, implicit methyl donor, and rapid later assembly. "
        "At 1 U MRM2 each step takes about 1 T in isolation by assumption. "
        "The joint exit ceiling only limits high demand."
    )
    mrm2: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    completion = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(4 / T, nonnegative=True)
    budget = share(exposed, capacity=ceiling * exposed, grant=proportional)
    methylate = flow(
        source=exposed, target=modified, rate=activity * mrm2 * exposed, publish_total=True,
    )
    unmarked_exit = cycle(
        rate=completion * mrm2 * exposed,
        per_cycle=[spend(1, exposed), form(1, dimer), form(1, mature)],
        publish_extent=True,
    )
    marked_exit = cycle(
        rate=completion * mrm2 * modified,
        per_cycle=[spend(1, modified), form(1, dimer), form(1, mature)],
        publish_extent=True,
    )


message = cell.stock(cytosol, "mterf4_mrna", U)
engaged = cell.stock(cytosol, "mterf4_ribosomes", U)
precursor = cell.stock(cytosol, "mterf4_precursor", U)
dimer = cell.stock(matrix, "mterf4_nsun4", U)
immature = cell.stock(matrix, "immature_mito_lsu", U)
exposed = cell.stock(matrix, "mterf4_exposed_lsu", U)
modified = cell.stock(matrix, "mterf4_methylated_lsu", U)
mature_large = cell.stock(matrix, "mitochondrial_large_subunits", U)
mrm2 = cell.stock(matrix, "mrm2", U)

supply = tr.Translation(
    message=message, free=tr.free, engaged=engaged, product=precursor,
).named("translate_mterf4")
exposure = Exposure(precursor=precursor, dimer=dimer, immature=immature, exposed=exposed)
maturation = LargeSubunitMaturation(
    mrm2=mrm2, dimer=dimer, exposed=exposed, modified=modified, mature=mature_large,
)
# Synthetic 10 T mean life, slow relative to assembly. Balance an
# illustrative 1 U MRM2 stock with effective supply.
loss = turnover.degradation(dimer, 0.1 / T, source="Assume loss of unbound dimer only.")
delivery = turnover.synthesis(mrm2, 0.1 * U / T, source="Pool MRM2 translation and import.")
retire = turnover.degradation(mrm2, 0.1 / T, source="Assume slow matrix MRM2 turnover.")

parts: tuple[Component, ...] = (
    supply, exposure, maturation, loss, delivery, retire,
    # Subunit joining in l03_mtif3 and COX1 priming in l03_co1_arrest.
    Access(pool=mature_large).named("mitochondrial_large_subunit_access"),
)
# A single scaffold cohort awaits a message pulse as in l03_mrps10.
start: dict[Stock, Quantity] = {
    message: 0 * U, engaged: 0 * U, precursor: 0 * U, dimer: 0 * U,
    immature: 1 * U, exposed: 0 * U, modified: 0 * U, mature_large: 0 * U, mrm2: 1 * U,
}


# MRM2 (UniProt Q9UI43, RHEA:47764) supplies the matrix pool read by LargeSubunitMaturation.
# Combine matrix entry and maturation into one effective transit. Count each completed chain
# once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "MRM2", mrm2, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
