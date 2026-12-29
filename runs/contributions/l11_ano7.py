"""Calcium-gated surface PS redistribution in an ANO7-positive cohort.

Follow ATP11A turnover and ORP6 access during a calcium pulse.
Net outward transfer is exposure minus inward return. Include both
leaflets and ER exchange partners in the PS inventory.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l05_orp6 import pm_ps
from runs.contributions.l11_atp11a import outer_ps
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class SurfaceScrambling(Component):
    source = (
        "Q6IWH7 RHEA:38663. PMC3650369 Suzuki et al., calcium-dependent "
        "PS exposure in TMEM16G-expressing cells. Assume human surface "
        "isoform 1 in a prostate epithelial context. Borrow ANO3 1 U "
        "calcium midpoint and 1/T exchange at unit carrier with equal "
        "leaflet capacities. No coupled chloride or calcium transport."
    )
    enzyme: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    transfer = parameter(1 / (U * T), nonnegative=True)
    _rate = transfer * enzyme * ca / (half + ca)
    expose = flow(source=inside, target=outside, rate=_rate * inside, publish_total=True)
    restore = flow(source=outside, target=inside, rate=_rate * outside, publish_total=True)


active = cell.stock(cytosol, "surface_ano7_isoform1", U)
parts: tuple[Component, ...] = (
    SurfaceScrambling(enzyme=active, inside=pm_ps, outside=outer_ps, ca=calcium),
    synthesis(active, 0 * U / T, source="Optional epithelial surface cohort."),
    degradation(active, 0.1 / T, source="Borrow ANO3 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
