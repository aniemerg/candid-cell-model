"""Additional TSPAN12 reserve at a retinal endothelial boundary.

At fixed low Norrin vary TSPAN12 and compare DVL2 uptake and LRP6
priming. Each contact holds one surface FZD4. Presented adds one
Norrin dimer. Handoff returns TSPAN12 before LRP6 binding and
commits two receptor chains to the existing Norrin pair.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l06_ndp import surface, dimer, pair
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CoReceptorPair(SkaPairing):
    source = (
        "PMID 39745873 TSPAN12/FZD4 heterodimer captures Norrin. "
        "Assume 1/(U T) association and 0.5/T escape as in WNT1. "
        "Select extra sites above the l06_ndp permissive background."
    )


class LigandPresentation(Component):
    source = (
        "PMID 39745873 purified lipid systems and coexpressing cells. "
        "Assume twofold unit-input capture advantage, 2 T escape, "
        "and 1 T handoff at unit free FZD4. Require TSPAN12 departure "
        "before LRP6 engagement because of ligand competition. Assume "
        "no direct enhancement of DVL affinity."
    )
    contact: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    presented: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    binding = parameter(2 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    capture = cycle(rate=binding * ligand * contact,
                    per_cycle=[move(1, ligand, presented), spend(1, contact)])
    detach = cycle(rate=escape * presented, per_cycle=[move(1, presented, ligand), form(1, contact)])
    handoff = cycle(rate=transfer * presented * second,
                    per_cycle=[move(1, presented, pair), spend(1, second), form(1, released)],
                    publish_extent=True)


free, contact, presented = states = tuple(cell.stock(cytosol, name, U) for name in (
    "surface_tspan12", "surface_tspan12_fzd4", "tspan12_fzd4_norrin"))
parts: tuple[Component, ...] = (
    Access(pool=dimer).named("norrin_presentation_access"),
    Access(pool=contact).named("tspan12_contact_access"),
    Access(pool=presented).named("tspan12_handoff_access"),
    # Free TSPAN12 is also taken by ADAM10 in l05_tspan12. One policy, owned here.
    Access(pool=free).named("l11_surface_tspan12_access"),
    CoReceptorPair(first=free, second=surface, pair=contact),
    LigandPresentation(contact=contact, ligand=dimer, presented=presented, second=surface, released=free, pair=pair),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
