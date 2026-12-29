"""One recycled SYT1 feeds the next fusion after SGIP1-alpha release.
Compare STON2 and SGIP1 uptake at finite surface sensor. Count bound,
captured and entered toward both SGIP1 and SYT1, captured also as a neck.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l08_ap1b import lattice
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_aak1 import neck, bud, amph, dynamin, membrane
from runs.contributions.l11_gapvd1 import coated
from runs.contributions.l11_kiaa0319 import DirectSelection
from runs.contributions.l11_picalm import SnareSelection
from runs.contributions.l11_ston2 import surface, ready
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class SynapticRetrieval(SnareSelection):
    source = (
        "R-HSA-8869438. PMID 31053155 hippocampal SYT1 retrieval by "
        "SGIP1-alpha, PMID 17626015 EPS15 and lipid association. "
        "Assume SGIP1 and STON2 sort alternative individual sensors "
        "through AP2, EPS15 permissive. Borrow STON2 1/(U T) capture, "
        "2 T escape and 1 T post-scission release to regenerate free "
        "adaptor. Allow two surface pools/T across both routes."
    )


class SensorDeparture(DirectSelection):
    source = (
        "Assume SGIP1-alpha accompanies SYT1 through scission as "
        "in STON2, retaining one neck per unit until release and "
        "charging one pooled GTP. Other accessories return rapidly."
    )


free, bound, captured, entered = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "free_sgip1_alpha", "sgip1_syt1", "sgip1_syt1_neck", "internal_sgip1_syt1",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=surface).named("surface_syt1_access"),
    SynapticRetrieval(free=free, surface=surface, bound=bound, internal=entered, ready=ready),
    SensorDeparture(surface=bound, pit=neck, captured=captured, internal=entered, membrane=bud,
                    patch=coated, epsin=membrane, coat=lattice, adaptor=amph, team=dynamin,
                    donor=gtp, released=gdp, pi=phosphate_c),
    synthesis(free, 0 * U / T, source="Conditional neuronal SGIP1-alpha pulse."),
    degradation(free, 0.05 / T, source="Borrow free STON2 20 T lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
