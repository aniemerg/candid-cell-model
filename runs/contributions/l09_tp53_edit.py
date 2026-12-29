"""R-HSA-5689973. PMIDs 20096447, 25578727 and 22085928
support p53 editing in human cells. Choose free cytosolic USP10
for the tagged monomer and nuclear USP24 or rapidly shuttling
USP42 for committed nuclear sets. Client availability across tag
writers and shuttling of the surface-accessible pool are assumptions.
Count one nuclear set per nuclear contact, one chain for USP10.
Compare G3BP1 and ZNRF3 capture alongside nuclear p53 availability.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l05_granule import usp10
from runs.contributions.l09_trim71 import chain, tagged
from runs.contributions.l09_ppil2 import p53, tagged as nuclear
from runs.contributions.l09_usp42 import active as usp42
from runs.contributions.l09_usp21 import Usp21Hydrolysis
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class P53Capture(InhibitorBinding):
    source = "Assume one enzyme per client, 1 T capture at unit partner and 0.5/T escape."


class P53Editing(Usp21Hydrolysis):
    source = "Assume 1/T complete stripping, buffered water. Record chain sets without inferring length."


usp24 = cell.stock(nucleus, "nuclear_active_usp24", U)
steps = [
    Access(pool=usp10).named("free_usp10_access"),
    Access(pool=usp24).named("nuclear_usp24_access"),
    Access(pool=nuclear).named("ube4b_extended_p53_access"),
    synthesis(usp24, 0 * U / T, source="Optional nuclear pulse."),
    degradation(usp24, 0.1 / T, source="Borrow USP42 10 T lifetime."),
    # USP13 can also restore active USP10 from a tagged cohort.
    synthesis(usp10, 0 * U / T, source="Retain existing optional G3BP1 partner pulse."),
    degradation(usp10, 0.1 / T, source="Borrow USP42 lifetime for free USP10."),
]
start: dict[Stock, Quantity] = {usp24: 0 * U}
for name, area, enzyme, substrate, product in (
    ("usp10", cytosol, usp10, tagged, chain),
    ("usp24", nucleus, usp24, nuclear, p53),
    ("usp42", nucleus, usp42, nuclear, p53),
):
    held = cell.stock(area, name + "_held_tagged_p53", U)
    packages = cell.stock(area, name + "_removed_p53_tags", U)
    start[held] = start[packages] = 0 * U
    steps.extend((
        Access(pool=held).named(name + "_p53_access"),
        P53Capture(inhibitor=enzyme, partner=substrate, bound=held).named(name + "_bind_p53"),
        P53Editing(occupied=held, enzyme=enzyme, site=product, returned=packages).named(name + "_edit_p53"),
    ))
parts: tuple[Component, ...] = tuple(steps)
