"""O75449. Limit incorporation of free p60 by CUL3-dependent loss.

PMID 19261606 implicates CUL3 and KLHDC5 (KLHL42) in mammalian
p60 ubiquitination and clearance. Select this E3 route before KATNB1
capture, leaving rings on their existing turnover path. Use one
functional adaptor set per l09_spop cytosolic core set and one
charged donor package per committed p60. Keep chain recycling outside
the pulse. The hepatocyte total cannot identify free mitotic p60.

At matched KATNA1 and KATNAL1 compare p80 allocation, extraction and
IFT74 loading across KLHL42 supply. Count tagged, busy and peptide
states once with free p60 and pairs, six per ring including occupied
and retired rings. Count one proteasome slot per busy substrate.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_spop import Assembly, Tagging, core_c
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l12_katnb1 import first
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


adaptor, active, tagged, busy, products = states = tuple(cell.stock(cytosol, name, U) for name in (
    "available_klhl42_sets", "active_crl3_klhl42", "tagged_katna1",
    "proteasome_katna1", "katna1_peptide_equivalents",
))
parts: tuple[Component, ...] = (
    synthesis(adaptor, 0 * U / T, source="Optional mitotic KLHL42 adaptor sets."),
    Assembly(core=core_c, adaptor=adaptor, active=active).named("assemble_klhl42"),
    degradation(active, 0.1 / T, source="Borrow 10 T CRL3 lifetime from KLHL3."),
    Access(pool=first).named("unpaired_katna1_access"),
    Tagging(ligase=active, donor=donor, client=first, tagged=tagged).named("klhl42_tag_katna1"),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_katna1"),
    Process(bound=busy, free=free, products=products).named("process_katna1"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
