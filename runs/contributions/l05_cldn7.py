"""OPM-Q96J92-O95471. PMID 17651736 renal epithelial association,
phosphorylation and chloride permeability support a conditional
WNK4-sensitive pore cohort. Ser206 was putative, so leave the site
unresolved. Increased permeability was clearest with variant kinase.
A 50% increase with normal kinase is a scenario assumption only.
Use preassembled renal pores distinct from corneal lateral CLDN7.
One phosphate per pore equivalent, no recovery before retirement.
Borrow WNK4 chloride inhibition and dilute transfer from l08_wnk4.
Use CLDN4/8 geometry and basal permeability. Count chloride across
lumen and interstitium, changing bath availability to KCC4."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import move
from runs.protein_turnover import synthesis, degradation
from runs.contributions.l08_wnk4 import wnk, chloride_in, atp_c, adp_c
from runs.contributions.l11_cldn8 import DuctChloride, docked, linked, lumen, chloride_out
from runs.contributions.l09_turnover import Access


class DuctPhosphorylation(Component):
    source = __doc__
    pore: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    chloride: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(
        rate=transfer * kinase * pore * atp * (1 * U / (1 * U + chloride)),
        per_cycle=[move(1, pore, marked), move(1, atp, adp)], publish_extent=True,
    )


pore = cell.stock(cytosol, "duct_cldn7_pore", U)
marked = cell.stock(cytosol, "duct_phospho_cldn7_pore", U)
reaction = DuctPhosphorylation(
    pore=pore,
    marked=marked,
    kinase=wnk,
    chloride=chloride_in,
    atp=atp_c,
    adp=adp_c,
)
parts: tuple[Component, ...] = (reaction, 
    DuctChloride(channels=pore, docked=docked, linked=linked, lumen=lumen,
                 serosa=chloride_out).named("duct_cldn7_basal"),
    DuctChloride(channels=marked, docked=docked, linked=linked, lumen=lumen,
                 serosa=chloride_out, permeability=0.075 / (U * T)).named("duct_cldn7_marked"),
    Access(pool=lumen).named("duct_luminal_chloride_access"),
    Access(pool=pore).named("duct_cldn7_access"),
    synthesis(pore, 0 * U / T, source="Optional renal junction incorporation."),
    *(degradation(s, 0.1 / T, source="Borrow CLDN17 residence.") for s in (pore, marked)),
)
start: dict[Stock, Quantity] = {
    pore: 0 * U,
    marked: 0 * U,
}
