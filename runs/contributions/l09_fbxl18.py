"""R-HSA-8854051. PMID 25654763 identifies FBXL7 Lys109 and
proteasomal disposal in cultured cell studies. In the existing mitotic
window assume accessibility only outside SCF. Each docked unit contains
one core, FBXL18 and FBXL7. Compare AURKA tagging at fixed SCF reserve.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_fbxl7 import MitoticAssembly, core, receptor, donor
from runs.contributions.l09_fem1a import Recognition
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class Fbxl7Capture(Recognition):
    source = (
        "Borrow reversible FEM1A docking and tagging at 1/T at unit "
        "partners and 0.5/T escape. One precharged chain package per "
        "K109 commitment. Return SCF intact."
    )


idle, active, held, tagged, busy, products = (cell.stock(cytosol, name, U) for name in (
    "mitotic_fbxl18", "mitotic_scf_fbxl18", "scf_fbxl18_fbxl7", "tagged_fbxl7",
    "proteasome_fbxl7", "fbxl7_peptide_equivalents"))
parts: tuple[Component, ...] = (
    synthesis(idle, 0 * U / T, source="Use mitotic pulses as for FBXL7."),
    degradation(active, 0.1 / T, source="Borrow assembled FBXL7 10 T lifetime."),
    MitoticAssembly(reserve=core, receptor=idle, active=active).named("assemble_fbxl18"),
    Access(pool=active).named("scf_fbxl18_access"),
    Access(pool=receptor).named("free_fbxl7_access"),
    Access(pool=held).named("held_fbxl7_access"),
    Fbxl7Capture(free=active, client=receptor, complexed=held, donor=donor, tagged=tagged),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_fbxl7"),
    Process(bound=busy, free=free, products=products).named("process_fbxl7"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (idle, active, held, tagged, busy, products)}
