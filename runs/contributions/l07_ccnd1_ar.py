"""P24385. PMID 11714699 reports direct cyclin D1 binding to AR
and CDK4-independent repression. PMID 21212260 supports reduced
AR residence at selected target loci. Apply only to an optional
androgen-responsive prostate context. As for FOXH1, model exclusion
from the dimer-competent pool before enhancer recruitment. The
resulting FKBP5 effect is an availability hypothesis, not evidence
of direct binding by cyclin D1 to FKBP5.

Compare nuclear import off and on at equal new cyclin D1. Free
cytosolic chains are then less available for CDK4 assembly. Track
FKBP51 delivery and HSP90 availability from l07_foxh1. One retained
complex contains one cyclin D1 and one ligand-bound AR. Only free
cyclin returns to the cytosolic turnover and assembly routes.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l04_hhex import product
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_rnf6 import client
from runs.nuclear_inventory import cell, nucleus


class CyclinTransit(Component):
    source = (
        "Conditional CDK-free nuclear delivery with buffered carrier. "
        "Compare 0 and 1/T entry, assume 2 T mean free residence. "
        "Exclude the separate prephosphorylated AMBRA1 cohort."
    )
    soluble: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    entry = parameter(0 / T, nonnegative=True)
    exit_rate = parameter(0.5 / T, nonnegative=True)
    enter = flow(source=soluble, target=available, rate=entry * soluble)
    leave = flow(source=available, target=soluble, rate=exit_rate * available)


class CyclinMask(NucleosomeContact):
    source = "PMID 11714699. Borrow FOXH1 1/(U T) AR binding and 2 T residence."


free = cell.stock(nucleus, "cdk_free_cyclin_d1", U)
bound = cell.stock(nucleus, "cyclin_d1_masked_ar", U)
parts: tuple[Component, ...] = (
    CyclinTransit(soluble=product, available=free),
    CyclinMask(reader=free, free=client, bound=bound),
    RemodelerAccess(pool=free).named("nuclear_free_cyclin_d1_access"),
)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
