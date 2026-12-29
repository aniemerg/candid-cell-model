"""Conditional early keratinocyte differentiation pulse. Compare
interchain and intrachain products at matched soluble loricrin and
exchangeable calcium. Two chains per dimer and one NH4+ per bond.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_tgm1 import LoricrinDimerization, calcium, client, linked, ammonium
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class EpidermalTgm5(LoricrinDimerization):
    source = (
        "O43548 RHEA:54816 PMID 11443109 full-length TGM5 crosslinks "
        "loricrin in vitro and appears in differentiating keratinocytes. "
        "Assume a cytosol-accessible interchain subset, no linkage-site "
        "assignment. Borrow TGM1 one effective calcium, 1 T unit binding "
        "and residence, 0.5/(U² T) unordered-pair coefficient. Buffer H+."
    )


available = cell.stock(cytosol, "full_length_tgm5", U)
active = cell.stock(cytosol, "calcium_bound_tgm5", U)
parts: tuple[Component, ...] = (
    Access(pool=available).named("tgm5_access"),
    synthesis(available, 0 * U/T, source="Optional differentiating keratinocyte TGM5 supply."),
    degradation(available, 0.1/T, source="Borrow unbound TGM1 10 T lifetime."),
    EpidermalTgm5(available=available, calcium=calcium, enzyme=active,
                  chain=client, dimer=linked, nitrogen=ammonium),
)
start: dict[Stock, Quantity] = {available: 0 * U, active: 0 * U}
