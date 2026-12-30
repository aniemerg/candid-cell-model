"""Q6PJ61. PMID 30171069, unstressed human cultured cells.
Select an already phosphorylated FBXO31 cohort with both required
marks and no other SCF partners. The Human Protein Atlas cell
entry ENSG00000103264 reports a cytosolic fraction. Co-access of
FBXO46 in that compartment is assumed. Keep phosphate equivalents
through peptide output. Compare SCF and proteasome availability
for FBXO17. No upstream kinase assignment or cell fate inference.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l09_btrc import PerRecognition
from runs.contributions.l09_fbxo17 import core, ScfAssembly, donor, Delivery
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class Fbxo31Recognition(PerRecognition):
    source = (
        "One client per assembled receptor. Borrow 1 T unit-input "
        "capture and transfer, 2 T residence, one precharged chain "
        "package and intact ligase recovery from the PER1 route."
    )


receptor, ligase, client, held, tagged, busy, retired = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "free_fbxo46", "scf_fbxo46", "primed_fbxo31", "scf_fbxo46_fbxo31",
        "tagged_fbxo31", "proteasome_fbxo31", "retired_fbxo31",
    )
)
parts: tuple[Component, ...] = (
    ScfAssembly(core=core, receptor=receptor, active=ligase).named("assemble_fbxo46"),
    Fbxo31Recognition(ligase=ligase, client=client, bound=held, package=donor, tagged=tagged),
    Access(pool=receptor).named("free_fbxo46_access"),
    Access(pool=ligase).named("scf_fbxo46_access"),
    Access(pool=held).named("scf_fbxo46_fbxo31_access"),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_fbxo31"),
    Process(bound=busy, free=free, products=retired).named("process_fbxo31"),
    synthesis(receptor, 0 * U / T, source="Optional soluble receptor pulse."),
    degradation(receptor, 0.1 / T, source="Borrow 10 T free lifetime from FBXO32."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

parts = (*parts, *shared_draws(client))
