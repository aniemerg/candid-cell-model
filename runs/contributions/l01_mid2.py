"""Q9UJV3. Compare EPS15 processing during a cytokinetic astrin pulse.
Count one SPAG5 per client, docked, tagged, captured or processed unit.
Docked retains one MID2. Captured retains one shared proteasome slot.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_fem1a import Recognition, donor
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AstrinRecognition(Recognition):
    source = (
        "PMID 26748699, human cell evidence for MID2 interaction, "
        "K409 ubiquitination and astrin turnover during cytokinesis. "
        "Assume intact bridge-associated astrin with a competent site. "
        "Borrow FEM1A 1 T unit capture and commitment, 2 T residence. "
        "Resolve one effective precharged E2 transfer package per "
        "commitment. Further chain growth and donor recycling implicit. "
        "Assume rapid bridge exit after marking and EPS15 processing rates."
    )


active, client, docked, tagged, captured, processed = (
    cell.stock(cytosol, name, U) for name in (
        "bridge_active_mid2", "bridge_astrin", "mid2_astrin", "tagged_astrin",
        "proteasome_astrin", "astrin_peptide_equivalents",
    )
)
parts: tuple[Component, ...] = (
    AstrinRecognition(free=active, client=client, complexed=docked, donor=donor, tagged=tagged),
    Access(pool=active).named("mid2_access"),
    Access(pool=docked).named("mid2_astrin_access"),
    Delivery(extracted=tagged, available=free, occupied=captured).named("deliver_astrin"),
    Process(bound=captured, free=free, products=processed).named("process_astrin"),
    synthesis(active, 0 * U / T, source="Optional cytokinetic ligase pulse only."),
    degradation(active, 0.1 / T, source="Borrow 10 T free ligase lifetime from SPOPL route."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, client, docked, tagged, captured, processed)}
