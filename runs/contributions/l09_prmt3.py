"""Soluble RPS2 pulse outside assembled 40S. O60678, RHEA:48096.

PMID 22795084, pH 8 assay. Use apparent Km 1 µM RPS2 as an encounter
saturation proxy, not a binding Kd. Assume local 1 µM/U protein and
10 µM/U SAM, giving 3.4 U for the measured 34 µM SAM Km. Follow one
arginine through both transfers, borrowing rapid shared donor access
from l06_eef2kmt. Count one SAH per methyl and buffer protons.

PMID 18573314 links PRMT3 interaction to reduced ubiquitination of
overexpressed RPS2. Treat sequestration as the protective state and
assign equal turnover eligibility to both free forms. No inference
of ribosome assembly failure or methylation-dependent stabilization.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l09_turnover import Access, Capture, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class S2Methylation(Component):
    source = (
        "Assume a processive two-transfer limit at 1/T for each saturated "
        "step and a 2 T residence before escape of unmethylated RPS2. "
        "Keep RPS2-bound PRMT3 out of other encounters until release."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    half = parameter(1 * U)
    half_sam = parameter(3.4 * U)
    encounter = parameter(1 / T, nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=encounter * enzyme * substrate / (half + substrate),
                 per_cycle=[move(1, substrate, complexed), spend(1, enzyme)])
    detach = cycle(rate=release * complexed,
                   per_cycle=[move(1, complexed, substrate), form(1, enzyme)])
    first = cycle(rate=turnover * complexed * donor / (half_sam + donor),
                  per_cycle=[move(1, complexed, mono), move(1, donor, spent)])
    second = cycle(rate=turnover * mono * donor / (half_sam + donor),
                   per_cycle=[move(1, mono, product), move(1, donor, spent), form(1, enzyme)],
                   publish_extent=True)


active = cell.stock(cytosol, "active_prmt3_sites", U)
substrate = cell.stock(cytosol, "soluble_rps2", U)
bound = cell.stock(cytosol, "prmt3_rps2", U)
mono = cell.stock(cytosol, "prmt3_rps2_mma", U)
product = cell.stock(cytosol, "soluble_rps2_adma", U)
busy = cell.stock(cytosol, "proteasome_rps2", U)
peptides = cell.stock(cytosol, "rps2_peptide_equivalents", U)
route = S2Methylation(enzyme=active, substrate=substrate, complexed=bound,
                      mono=mono, product=product, donor=sam, spent=sah)
parts: tuple[Component, ...] = (
    route, Access(pool=active).named("prmt3_access"), Access(pool=bound).named("prmt3_rps2_access"),
    Access(pool=substrate).named("rps2_access"),
    synthesis(active, 0.05 * U / T, source="Assume balanced assembly at unit stock."),
    degradation(active, 0.05 / T, source="Assume 20 T free lifetime."),
    Capture(protein=substrate, free=free, bound=busy).named("capture_rps2"),
    Capture(protein=product, free=free, bound=busy).named("capture_rps2_adma"),
    Process(bound=busy, free=free, products=peptides).named("process_rps2"),
)
# Optional matching eligibility on both captures lumps ubiquitin licensing.
# Include both bound states in PRMT3 and RPS2 totals. Busy also holds a slot.
start: dict[Stock, Quantity] = {active: 1 * U, **{
    s: 0 * U for s in (substrate, bound, mono, product, busy, peptides)
}}


# PRMT3 (UniProt O60678, RHEA:48096) supplies the cytosol pool read by S2Methylation.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "PRMT3", active, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
