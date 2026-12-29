"""At matched endophilin input vary ATXN2 and compare CIN85 capture
of EGFR-bound c-Cbl against dynamin-dependent coat removal. Both
complexes retain ATXN2. The CIN85 state also retains endophilin A1,
the A3 state one free monomer diverted from A2 pairing.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l07_sh3gl2 import held
from runs.contributions.l09_shkbp1 import Cin85Selection
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_sh3gl3 import a3, pair
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AtaxinContact(Cin85Selection):
    source = (
        "Q99700 PMID 18602463 human brain interaction screen, CIN85 "
        "SH3 binding and endophilin association. Assume CIN85 retains "
        "A1 while ATXN2 excludes c-Cbl or SHKBP1 from one effective "
        "site. Alternative A3 association assumed to withhold A3 from "
        "A2 pairing and prevent concurrent CIN85 binding. Borrow SHKBP1 "
        "1/(U T) binding and 2 T residence for both, no independent "
        "direct EGFR binding inferred. Share A3 and A2-A3 pairing "
        "products between competing sinks above two pools per T."
    )


free, scaffold, occupied = (
    cell.stock(cytosol, name, U) for name in (
        "available_atxn2", "atxn2_cin85_sh3gl2", "atxn2_sh3gl3",
    )
)
parts: tuple[Component, ...] = (
    AtaxinContact(inhibitor=free, partner=held, bound=scaffold).named("atxn2_cin85"),
    AtaxinContact(inhibitor=free, partner=a3, bound=occupied).named("atxn2_endophilin"),
    Access(pool=free).named("atxn2_access"),
    Access(pool=a3).named("sh3gl3_access"),
    Access(pool=pair).named("sh3gl3_sh3gl1_access"),
    synthesis(free, 0 * U / T, source="Optional ATXN2 pulse, excluding RNP-associated material."),
    degradation(free, 0.1 / T, source="Borrow free SHKBP1 10 T lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, scaffold, occupied)}
