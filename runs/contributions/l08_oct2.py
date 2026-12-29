"""MAR06245, SLC22A2. PMID 15817714 reports epithelial localization
and bidirectional human OCT2 acetylcholine transport. Use apparent
uptake Km ~0.15 mM as a proxy for both directions at 0.1 mM/U.

Choose an airway epithelial pulse with stored cytosolic acetylcholine
and no neuronal vesicle cohort. Compare ACHE choline output at matched
initial acetylcholine with and without OCT2. Net outward extent transfers
one free ester per cycle. Include both hydrolysis and ligand binding
in the external balance where present.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_cht1 import acetylcholine
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_chrne import ligand
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class OctTwo(Component):
    source = (
        "Assume equal accessible volumes, negligible competitors and "
        "1/T maximum uptake per site. As for OCT1, put voltage dependence "
        "on efflux only. Use exp(F V/RT) ~0.224 for a monocation at an "
        "imposed -40 mV and 310 K. No voltage dynamics."
    )
    sites: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    bias = parameter(0.224, nonnegative=True)
    half = parameter(1.5 * U, within=(0.001, 1000))
    _rate = turnover * sites / (half + inside + outside)
    release = flow(source=inside, target=outside, rate=_rate * bias * inside, publish_total=True)
    uptake = flow(source=outside, target=inside, rate=_rate * outside, publish_total=True)


surface = cell.stock(cytosol, "apical_slc22a2", U)
route = OctTwo(sites=surface, inside=acetylcholine, outside=ligand)
parts: tuple[Component, ...] = (
    route, Access(pool=acetylcholine).named("cytosolic_acetylcholine_access"),
    synthesis(surface, 0 * U / T, source="Optional airway OCT2 cohort."),
    degradation(surface, 0.1 / T, source="Borrow OCT1 illustrative residence."),
)
start: dict[Stock, Quantity] = {surface: 0 * U}
