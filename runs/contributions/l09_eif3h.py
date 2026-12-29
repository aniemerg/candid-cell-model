"""O15372. PMID 32269044 reports an EIF3H deubiquitinase
activity on YAP. Transfer only the substrate reaction to an
optional cytosolic pulse. Assume a metal-loaded enzyme cohort
outside translating complexes. No assignment of DUB activity to
the entire initiation machinery or of endogenous abundance.
Compare PDLIM7 capture at matched pretagged YAP and variable EIF3H.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_pdlim7 import yap
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l09_usp26 import RescueSMAD7
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class YAPRescue(RescueSMAD7):
    source = (
        "Borrow USP26 whole-package removal at 1/T at unit DUB. "
        "Buffer water. Select a pretagged cohort competent for "
        "PDLIM7 after removal. No activating phosphorylation "
        "inferred. Keep released ubiquitin material as packages."
    )


enzyme, tagged, material, busy, products = (
    cell.stock(cytosol, name, U) for name in (
        "available_eif3h_dub", "tagged_yap1", "yap1_detached_ubiquitin_packages",
        "proteasome_yap1", "yap1_peptide_equivalents",
    )
)
# Add tagged, busy and products to total YAP alongside mobile,
# PDLIM7-bound, imported and TEAD-bound states. Include busy in capacity.
parts: tuple[Component, ...] = (
    YAPRescue(enzyme=enzyme, client=tagged, restored=yap, material=material),
    Access(pool=tagged).named("tagged_yap_access"),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_yap1"),
    Process(bound=busy, free=free, products=products).named("process_yap1"),
    synthesis(enzyme, 0 * U / T, source="Conditional DUB pulse."),
    degradation(enzyme, 0.1 / T, source="Borrow USP26 illustrative lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (enzyme, tagged, material, busy, products)}
