"""Q9H469, PMID 21572392. SCF-FBXL15 targets SMURF1 for
proteasomal degradation in cellular BMP signaling studies. Use
the existing cytosolic osteogenic cohort. Exclude HECT-loaded
and RUNX2-engaged SMURF1, retaining basal idle loss. Compare
RUNX2 occupancy on SMURF1 versus WWP1. Count both ligases in
the SCF-client state and SMURF1 through proteasome clearance.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_btrc import ScfAssembly, PerRecognition, core, donor
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_smurf1 import active as smurf
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SmurfRecognition(PerRecognition):
    source = (
        "Assume one SMURF1 per SCF, 1 T encounter at unit input "
        "and 2 T escape as for BTRC. Use one precharged package "
        "per substrate independent of SMURF1 catalytic activity."
    )


adaptor, active, held, tagged, busy, products = (
    cell.stock(cytosol, name, U) for name in (
        "available_fbxl15", "active_scf_fbxl15", "scf_fbxl15_smurf1",
        "tagged_smurf1", "proteasome_smurf1", "smurf1_peptide_equivalents",
    )
)
parts: tuple[Component, ...] = (
    ScfAssembly(core=core, receptor=adaptor, active=active).named("assemble_fbxl15"),
    synthesis(adaptor, 0 * U / T, source="Optional FBXL15 cohort."),
    degradation(active, 0.1 / T, source="Borrow BTRC 10 T assembled lifetime."),
    SmurfRecognition(ligase=active, client=smurf, bound=held, package=donor, tagged=tagged),
    Access(pool=active).named("fbxl15_active_access"),
    Access(pool=held).named("fbxl15_held_access"),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_smurf1"),
    Process(bound=busy, free=free, products=products).named("process_smurf1"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (adaptor, active, held, tagged, busy, products)}
