"""At equal recovered AP2 compare epsin cargo capture and GAPVD1
uncoating with varying AAK1 and a finite bud-ready membrane cohort.

Each marked pit holds AP2, clathrin, EPN3, PIP2 and one phosphate.
Each released patch retains the AP2 phosphate until GAPVD1 turnover.
Include the bud-ready pulse in membrane totals alongside coated,
GAPVD1-bound and early endosome patches. Exclude EGFR-bound pits.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_ap1b import lattice
from runs.contributions.l09_epsin_egfr import competent
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l11_epn3 import membrane
from runs.contributions.l11_gapvd1 import coated
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MuTwoPhosphorylation(Component):
    source = (
        "Reactome R-HSA-8856813. PMID 11877461 AAK1 bound to alpha "
        "adaptin phosphorylates mu2. PMID 14617351 clathrin stimulation. "
        "Use one AP2M1 Thr156 per AP2 heterotetramer with either alpha "
        "isoform, one beta2 and one sigma2. Assume catalytic encounters "
        "on EPN3 pits, other cargo permissive and H+ buffered. Lump "
        "scission and rapid clathrin and EPN3-lipid recycling at 1/T "
        "at unit available membrane as for GAPVD1. Assume marking at "
        "1/T at unit kinase and ATP. Hepatocyte total subunit counts "
        "and lifetimes (PMIDs 35579278 and 29449567) lack assembled "
        "fraction, ploidy and unit mappings. Reuse existing coat turnover."
    )
    kinase: Stock = reads_amount(U)
    pit: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    bud: Stock = reads_amount(U)
    patch: Stock = reads_amount(U)
    epsin: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(1 / (U * T), nonnegative=True)
    mark = cycle(rate=activity * kinase * pit * atp,
                 per_cycle=[move(1, pit, marked), move(1, atp, adp)], publish_extent=True)
    dispatch = cycle(rate=release * marked * bud,
                     per_cycle=[move(1, marked, patch), spend(1, bud), form(1, epsin), form(1, lattice)],
                     publish_extent=True)


kinase = cell.stock(cytosol, "active_pit_aak1", U)
marked = cell.stock(cytosol, "epn3_clathrin_pt156_ap2", U)
bud = cell.stock(cytosol, "ap2_bud_ready_membrane", U)
parts: tuple[Component, ...] = (
    MuTwoPhosphorylation(kinase=kinase, pit=competent, marked=marked, bud=bud, patch=coated,
                       epsin=membrane, lattice=lattice, atp=atp_c, adp=adp_c),
    synthesis(kinase, 0 * U / T, source="Optional active pit input."),
    degradation(kinase, 0.05 / T, source="Borrow GAK 20 T lifetime."),
)
start: dict[Stock, Quantity] = {kinase: 0 * U, marked: 0 * U, bud: 0 * U}
