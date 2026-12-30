"""Reactome R-HSA-5618328. Compare mobile KRIT1 after compression at
matched lattice sites with and without acetyl donor. Count all open,
occupied and damaged sites. Follow damage into HDAC6 recycling and count released acetate.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, move, parameter, proportional,
    reads_amount, share,
)
from runs.contributions.l01_naa80 import donor, coa
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_krit1 import krit
from runs.contributions.l12_krit_tracks import sites, LatticeRetention
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class LatticeAcetylation(Component):
    source = (
        "PMID 28428427, compression in cells and reconstituted microtubule "
        "breakage. Assume one representative luminal alpha-tubulin K40 per "
        "cytoplasmic KRIT1 site. Sample modification and damage only during "
        "unoccupied intervals. No direct KRIT1 affinity effect. Borrow NAA80 "
        "transfer scale with lumen access implicit, buffer proton. Assume "
        "a 4 T mean site lifetime under load and a twofold extension after "
        "acetylation. Set breakage to zero for unloaded tracks."
    )
    enzyme: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    cofactor: Stock = reads_amount(U)
    damaged: Stock = reads_amount(U)
    damaged_ac: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    breakage = parameter(0.25 / T, nonnegative=True)
    ceiling = parameter(3 / T, nonnegative=True)
    bare_access = share(bare, capacity=ceiling * bare, grant=proportional)
    modified_access = share(modified, capacity=ceiling * modified, grant=proportional)
    # Conditional kinetic update. These terms supersede the dilute or
    # illustrative midpoint assumptions for the named substrates only.
    # ATAT1 Q5SQI0, human apparent Km 2.2 uM for acetyl-CoA, PMID 21068373, 23071314.
    # Assume 100 micromolar per U for acetyl_coa. Retain the original low-substrate slope.
    apparent_atat1_acetyl = parameter(0.022 * U, within=(1e-8, 100000))
    mark = cycle(rate=(transfer * enzyme * bare * acetyl)
                 * apparent_atat1_acetyl / (apparent_atat1_acetyl + acetyl),
                 per_cycle=[move(1, bare, modified), move(1, acetyl, cofactor)],
                 publish_extent=True)
    damage = flow(source=bare, target=damaged, rate=breakage * bare)
    damage_ac = flow(source=modified, target=damaged_ac, rate=breakage * modified / 2)


active, marked, bound, broken, broken_ac = (
    cell.stock(cytosol, name, U) for name in (
        "active_atat1", "krit1_lattice_k40ac", "krit1_bound_k40ac",
        "damaged_krit1_site", "damaged_krit1_site_k40ac",
    )
)
parts: tuple[Component, ...] = (
    LatticeAcetylation(enzyme=active, bare=sites, modified=marked, acetyl=donor,
                       cofactor=coa, damaged=broken, damaged_ac=broken_ac),
    LatticeRetention(mobile=krit, open_sites=marked, occupied=bound).named("krit1_k40ac"),
    # The enzyme pool is claimed by pit recruitment (l12_ap2_atat1), TAK1
    # activation (l12b_atat1_tak1) and its own loss, with no allocation
    # policy. Add the one policy here, in the owner's file.
    Access(pool=active).named("active_atat1_access"),
    synthesis(active, 0.05 * U / T, source="Assume effective supply supporting 1 U active ATAT1."),
    degradation(active, 0.05 / T, source="Borrow TTLL7 20 T transferase lifetime."),
)
start: dict[Stock, Quantity] = {
    active: 1 * U, marked: 0 * U, bound: 0 * U, broken: 0 * U, broken_ac: 0 * U,
}
