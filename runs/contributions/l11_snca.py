"""Presynaptic SNCA chaperoning in the terminal VAMP2 cycle.

At fixed delivered VAMP2 vary soluble alpha-synuclein. Compare Munc18
template occupancy, complete trans bundles and STON2 fusion. Include
one VAMP2 per primed unit, one syntaxin and mature SNAP25 per bundle.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_zdhhc17 import terminal, syntaxin, available, assembled
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class VesicleEncounter(SkaPairing):
    source = (
        "P37840 PMID 20798282 presynaptic alpha-synuclein binds VAMP2. "
        "Use one effective unit per exposed vesicular site with rapid "
        "lipid binding. Match terminal amisyn encounters at 1/(U T) "
        "and 0.5/T dissociation. Keep the soluble and functional forms."
    )


class AssistedAssembly(Component):
    source = (
        "PMID 20798282 in vitro and mouse neuronal SNARE assembly. "
        "Assume rapid chaperone return on zippering with twice basal "
        "SNAP25 capture rate, matching Munc18 completion at unit "
        "partners. Preformed bundles enter existing calcium-dependent "
        "fusion. Both assembly routes share all three SNARE stocks."
    )
    primed: Stock = reads_amount(U)
    stx: Stock = reads_amount(U)
    snap: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    bundle: Stock = reads_amount(U)
    zipper = parameter(2 / (U * U * T), nonnegative=True)
    complete = cycle(rate=zipper * primed * stx * snap,
                     per_cycle=[move(1, primed, bundle), form(1, free), spend(1, stx), spend(1, snap)],
                     publish_extent=True)


free = cell.stock(cytosol, "terminal_soluble_snca", U)
primed = cell.stock(cytosol, "terminal_snca_vamp2", U)
parts: tuple[Component, ...] = (
    Access(pool=free).named("snca_capture_or_loss"),
    Access(pool=primed).named("snca_vamp2_access"),
    VesicleEncounter(first=free, second=terminal, pair=primed),
    AssistedAssembly(primed=primed, stx=syntaxin, snap=available, free=free, bundle=assembled),
    synthesis(free, 0 * U / T, source="Optional presynaptic SNCA supply."),
    degradation(free, 0.05 / T, source="Borrow Munc18 free lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {free: 0 * U, primed: 0 * U}
