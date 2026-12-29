"""Q3KNV8. PMC5766968 Pcgf3/5 association data and PMC8428331
mouse ESC evidence for broad PRC1.3/5-dependent H2AK119ub1
motivate a conditional human PCGF3 writer. Select the RNF2 and
RYBP variant without AUTS2 or inhibitory CK2 modification.
Do not assign activity to preassembled l07_rybp cores. Compare
JARID2 tethering and alternative RYBP allocation at fixed RNF2.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l07_pcgf6 import Assembly, Writer
from runs.contributions.l07_ring2 import ring2
from runs.contributions.l07_rybp import rybp
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, h2a, h2aub, nucleus
from runs.protein_turnover import degradation, synthesis


class Pcgf3Assembly(Assembly):
    source = (
        "Use one PCGF3 partner set per RYBP and RNF2. Borrow PRC1.6 "
        "1 T unit encounter and 2 T residence. Only free subunits turn over."
    )


class Pcgf3Writing(Writer):
    source = (
        "Assume buffered E2-Ub and PRC1.6 activity 0.15/(U T). "
        "One H2AK119ub per exposed site. No promoter specificity."
    )


partner = cell.stock(nucleus, "available_pcgf3_set", U)
complexed = cell.stock(nucleus, "prc13_rnf2_rybp_writer", U)
parts: tuple[Component, ...] = (
    Pcgf3Assembly(ring=ring2, partners=partner, reader=rybp, active=complexed),
    Pcgf3Writing(enzyme=complexed, available=h2a, modified=h2aub),
    Access(pool=partner).named("pcgf3_set_access"),
    synthesis(partner, 0 * U / T, source="Optional AUTS2-free PCGF3 partner supply."),
    degradation(partner, 0.05 / T, source="Borrow 20 T lifetime from free AEBP2."),
)
start: dict[Stock, Quantity] = {partner: 0 * U, complexed: 0 * U}
