"""Q969P5. PMID 15531760, cardiac cell and mouse evidence
for SCF-atrogin-1 ubiquitylation of calcineurin A. Assume the
accessible human A subunit is PPP3CA. Treat local alpha-actinin-2
as permissive and restrict to molecules outside the MYOZ2 and
CSRP3 assemblies. Follow Z-disc recruitment at equal calcineurin.
One A subunit per tagged, occupied or peptide-equivalent unit.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_myoz3 import calcineurin
from runs.contributions.l09_fbxo17 import core, ScfAssembly, donor, Tagging, Delivery
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AtroginTransfer(Tagging):
    source = (
        "Borrow FBXO17 cytosolic SCF recruitment, one donor package "
        "and 1 T transfer at unit inputs. Keep the SCF available. "
        "No chain length assignment. Use the common proteasome "
        "delivery and processing rates without tissue calibration."
    )


receptor, ligase, marked, occupied, products = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "unbound_fbxo32", "scf_fbxo32", "tagged_ppp3ca", "proteasome_ppp3ca",
        "ppp3ca_peptide_equivalents",
    )
)
parts: tuple[Component, ...] = (
    ScfAssembly(core=core, receptor=receptor, active=ligase).named("assemble_fbxo32"),
    AtroginTransfer(ligase=ligase, donor=donor, client=calcineurin, tagged=marked),
    Delivery(extracted=marked, available=free, occupied=occupied).named("deliver_ppp3ca"),
    Process(bound=occupied, free=free, products=products).named("process_ppp3ca"),
    Access(pool=receptor).named("fbxo32_access"),
    synthesis(receptor, 0 * U / T, source="Optional cardiac atrogin pulse."),
    degradation(receptor, 0.1 / T, source="Assume 10 T free lifetime and SCF protection."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
