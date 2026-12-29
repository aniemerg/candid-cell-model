"""Q5VVQ6. PMC5422760 cellular ITCH deubiquitination and stability
data. Select a cytosolic pulse of turnover-committed ITCH before
proteasomal capture. Keep this distinct from catalytic thioesters
and K63 self-modification (S0006295208005169). Assume rapid access
of recovered ITCH to ENTREP1 and arrestin-selected NOTCH1. Include
the pulse in ITCH totals without changing basal synthesis or loss.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_arrdc1 import itch
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l09_uchl3 import Deconjugation
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ItchRescue(Deconjugation):
    source = (
        "Assume one accessible chain per ITCH, 1/(U T) dilute "
        "cleavage like UCHL3, water buffered. Release a chain "
        "equivalent without assigning bond type or monomer count. "
        "Retain one tag equivalent in each proteasome product."
    )


enzyme, tagged, released, busy, products = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "itch_accessible_yod1", "turnover_tagged_itch", "itch_released_tag_sets",
        "proteasome_itch", "itch_peptide_equivalents",
    )
)
parts: tuple[Component, ...] = (
    ItchRescue(enzyme=enzyme, adduct=tagged, peptide=itch, free=released),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_itch"),
    Process(bound=busy, free=free, products=products).named("process_itch"),
    Access(pool=tagged).named("turnover_itch_access"),
    # l09_vcp_yod1 docks free YOD1 on VCP beside the loss below. One policy, published here.
    Access(pool=enzyme).named("itch_accessible_yod1_access"),
    synthesis(enzyme, 0 * U / T, source="Optional active cytosolic YOD1 cohort."),
    degradation(enzyme, 0.1 / T, source="Borrow ITCH idle 10 T lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
