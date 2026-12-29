"""Finite BPOZ-2 recruitment competes with cytosolic Kelch adaptors.

R03 Q969K4 row 595946 supports interaction with CUL3. PMID 18459963
reports binding, ubiquitylation and loss of eEF1A1 with BPOZ-2.
Model only this isoform and a supplied soluble eEF1A1 cohort. The IPI
observation for Q05639 does not establish eEF1A2 degradation. Ribosome
completion rates do not resolve elongation factors in this comparison.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_spop import Assembly, Tagging, core_c
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_turnover import Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


adaptor = cell.stock(cytosol, "bpoz2_competent_sets", U)
active = cell.stock(cytosol, "active_crl3_bpoz2", U)
client = cell.stock(cytosol, "accessible_eef1a1", U)
tagged = cell.stock(cytosol, "tagged_eef1a1", U)
occupied = cell.stock(cytosol, "proteasome_eef1a1", U)
products = cell.stock(cytosol, "eef1a1_peptide_equivalents", U)
# Assume one functional adaptor set per paired CUL3 unit. Copy neither
# a molecular dimer count nor a measured affinity from KLHL5. Matched
# assembly hazards isolate availability of the shared core.
assembly = Assembly(core=core_c, adaptor=adaptor, active=active).named("assemble_bpoz2")
tagging = Tagging(ligase=active, donor=donor, client=client, tagged=tagged).named("tag_eef1a1")
parts: tuple[Component, ...] = (
    assembly, tagging,
    synthesis(adaptor, 0 * U / T, source="Only the finite adaptor pulse is followed."),
    degradation(active, 0.1 / T, source="Borrow 10 T assembled lifetime from KLHL5."),
    Delivery(extracted=tagged, available=free, occupied=occupied).named("deliver_eef1a1"),
    Process(bound=occupied, free=free, products=products).named("process_eef1a1"),
)
# Compare KLHL5 assembly with and without the adaptor, initially with
# client held absent to separate core competition from donor demand.
start: dict[Stock, Quantity] = {
    adaptor: 0.25 * U, active: 0 * U, client: 0 * U, tagged: 0 * U,
    occupied: 0 * U, products: 0 * U,
}
