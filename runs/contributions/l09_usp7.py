"""R-HSA-5689950. PMIDs 11923872, 15053880, 15916963, 16964248.
Select the shuttling fraction of USP7. Assume TRIM71 and UBTD1
products accessible regardless of tag writer. For FOXO4 and PTEN
supply only monoubiquitinated, otherwise unmodified nuclear pulses.
Lump export with cleavage so cytosolic kinases see the returned
proteins. Resolve one Ub there, retaining unknown chain packages
from the other three clients in a separate counter.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l05_frk import protein
from runs.contributions.l07_rala_foxo4 import fox
from runs.contributions.l09_trim71 import chain, tagged as p53
from runs.contributions.l09_usp2 import mobile, tagged, client, marked
from runs.contributions.l09_usp21 import Usp21Hydrolysis
from runs.contributions.l09_uba6 import ubiquitin
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.nuclear_inventory import cell, nucleus
from runs.expression_inventory import cytosol
from runs.protein_turnover import synthesis, degradation


class Usp7Binding(InhibitorBinding):
    source = (
        "PMID 16402859 TRAF-like domain binding to human MDM2 peptide "
        "Kd 3 micromolar, sevenfold tighter than p53. Assume 3 micromolar/U "
        "and 1/(U T) association for intact clients. Use 1/T escape for "
        "MDM2 and 7/T for p53. Other clients take 1/T as a reference."
    )


class Usp7Release(Usp21Hydrolysis):
    source = "Borrow 1/T complete editing of bound client from USP21, buffered water."


active = cell.stock(cytosol, "mobile_usp7", U)
packages = cell.stock(cytosol, "usp7_detached_packages", U)
fox_ub = cell.stock(nucleus, "monoub_foxo4", U)
pten_ub = cell.stock(nucleus, "monoub_pten", U)
steps = [
    synthesis(active, 0 * U / T, source="Optional mobile cohort."),
    degradation(active, 0.1 / T, source="Borrow 10 T USP2a lifetime."),
    Access(pool=active).named("mobile_usp7_access"),
    Access(pool=p53).named("trim71_p53_access"),
]
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, packages, fox_ub, pten_ub)}
for label, area, substrate, product, returned, off in (
    ("mdm2", cytosol, tagged, mobile, packages, 1),
    ("mdm4", cytosol, marked, client, packages, 1),
    ("p53", cytosol, p53, chain, packages, 7),
    ("pten", nucleus, pten_ub, protein, ubiquitin, 1),
    ("foxo4", nucleus, fox_ub, fox, ubiquitin, 1),
):
    held = cell.stock(area, "usp7_ub_" + label, U)
    start[held] = 0 * U
    steps.extend((
        Access(pool=held).named("usp7_held_" + label),
        Usp7Binding(inhibitor=active, partner=substrate, bound=held, release=off / T).named("usp7_bind_" + label),
        Usp7Release(occupied=held, enzyme=active, site=product, returned=returned).named("usp7_release_" + label),
    ))
parts: tuple[Component, ...] = tuple(steps)
