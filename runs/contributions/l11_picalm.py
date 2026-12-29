"""Retrieve post-fusion VAMP2 to the same pool supplied by KIF1A.

Compare terminal SNAP25 assembly and KIAA0319 capture at fixed AP2.
Count bound, captured and entered in both VAMP2 and PICALM totals.
Captured includes all neck constituents, entered precedes unmasking.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_ap1b import lattice
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_aak1 import neck, bud, amph, dynamin, membrane
from runs.contributions.l11_gapvd1 import coated
from runs.contributions.l11_kiaa0319 import DirectSelection
from runs.contributions.l12_kif1a import terminal
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class SnareSelection(Component):
    source = (
        "R-HSA-8867613 PMID 22118466 direct CALM ANTH association with "
        "free R-SNARE motifs. Select PICALM and VAMP2, transfer cell-line "
        "binding to a neuronal retrieval pulse. Exclude assembled SNAREs. "
        "Assume one adaptor per cargo, unit encounter and unmasking rates "
        "and 2 T escape as in AP2 selection. Lump terminal sorting into "
        "unmasking. Hepatocyte VAMP3 total cannot set neuronal VAMP2."
    )
    free: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    available = share(free, capacity=limit * free, grant=proportional)
    choice = share(bound, capacity=limit * bound, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=binding * free * surface, per_cycle=[move(1, surface, bound), spend(1, free)])
    detach = cycle(rate=escape * bound, per_cycle=[move(1, bound, surface), form(1, free)])
    recover = cycle(rate=turnover * internal, per_cycle=[move(1, internal, ready), form(1, free)],
                    publish_extent=True)


class SnareEntry(DirectSelection):
    source = "Assume PICALM-bound VAMP2 enters a mature neck at KIAA0319 encounter and scission rates."


free, surface, bound, captured, entered = (
    cell.stock(cytosol, name, U) for name in (
        "available_picalm", "surface_vamp2", "picalm_vamp2", "picalm_vamp2_neck", "internal_picalm_vamp2",
    )
)
parts: tuple[Component, ...] = (
    SnareSelection(free=free, surface=surface, bound=bound, internal=entered, ready=terminal),
    SnareEntry(surface=bound, pit=neck, captured=captured, internal=entered, membrane=bud,
               patch=coated, epsin=membrane, coat=lattice, adaptor=amph, team=dynamin,
               donor=gtp, released=gdp, pi=phosphate_c),
    synthesis(free, 0 * U / T, source="Optional terminal PICALM pulse."),
    degradation(free, 0.05 / T, source="Borrow pit AAK1 20 T lifetime while free."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, surface, bound, captured, entered)}
