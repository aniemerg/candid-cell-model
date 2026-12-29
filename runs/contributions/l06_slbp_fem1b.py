"""In an optional G1 cohort compare free SLBP remaining for later
histone processing with and without FEM1B. Count one SLBP per captured,
tagged, proteasome-bound or processed equivalent, plus RNA-bound forms.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l04_h2a_slbp import slbp
from runs.contributions import l09_fem1a as ligase, l09_turnover as turnover
from runs.contributions.l09_erad import Delivery
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class SlbpRecognition(ligase.Recognition):
    source = (
        "Q14493 and PMID 28118078 support CRL2-FEM1 control of SLBP "
        "in G1. Select FEM1B, separate from FEM1A generic substrates. "
        "Assume rapid shuttling of available SLBP as in l04_h2a_export. "
        "Only free SLBP is eligible. Borrow 1 T unit capture, 2 T escape "
        "and one charged ubiquitin package per commitment from FEM1A. "
        "No SCF-cyclin F contribution assigned to this interval."
    )


active, bound, tagged, occupied, products = (
    cell.stock(cytosol, name, U) for name in (
        "active_crl2_fem1b", "fem1b_slbp", "tagged_slbp", "proteasome_slbp", "slbp_peptide_equivalents",
    )
)
parts: tuple[Component, ...] = (
    SlbpRecognition(free=active, client=slbp, complexed=bound, donor=ligase.donor, tagged=tagged),
    Delivery(extracted=tagged, available=turnover.free, occupied=occupied).named("deliver_slbp"),
    turnover.Process(bound=occupied, free=turnover.free, products=products).named("process_slbp"),
    turnover.Access(pool=active).named("free_fem1b_access"),
    turnover.Access(pool=bound).named("bound_fem1b_access"),
    synthesis(active, 0 * U / T, source="Optional G1 active CRL2-FEM1B supply."),
    degradation(active, 0.1 / T, source="Borrow free CRL2-FEM1A lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, bound, tagged, occupied, products)}
