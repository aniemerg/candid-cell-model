"""Neuron-like pulse of docked dense-core vesicles.

Track docked + occupied + fused. Occupied is the primed subset here.
CAPS2 returns after unpriming or fusion. Use shared calcium as signal,
and shared NSF with ATP for recycling dedicated neuronal SNARE sets.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l11_cog import SnareReuse, nsf
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DenseCoreRelease(Component):
    source = (
        "Q86UW7 rows 516850-1 IEA. PMC4750925, neuroendocrine cell "
        "CAPS recruitment and dense-core priming. Extrapolate to CADPS2. "
        "Condition on docking and approximate priming by one occupied "
        "site. Assume 1 T loading at unit supply, 2 T residence without "
        "fusion and l11_exocyst pairing rate at 1 U exchangeable calcium. "
        "Hold scaffold total fixed for this short interval. Calcium is "
        "a permissive proxy without sequestration or current modeling."
    )
    docked: Stock = reads_amount(U)
    caps: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    fused: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    cis: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    pairing = parameter(2 / (U * U * T), nonnegative=True)
    prime = cycle(
        rate=binding * caps * docked, per_cycle=[move(1, docked, occupied), spend(1, caps)],
    )
    unprime = cycle(
        rate=release * occupied, per_cycle=[move(1, occupied, docked), form(1, caps)],
    )
    fuse = cycle(
        rate=pairing * signal * ready * occupied,
        per_cycle=[move(1, occupied, fused), move(1, ready, cis), form(1, caps)],
        publish_extent=True,
    )


docked = cell.stock(cytosol, "docked_dense_core_vesicles", U)
caps = cell.stock(cytosol, "free_cadps2", U)
occupied = cell.stock(cytosol, "cadps2_primed_vesicles", U)
fused = cell.stock(cytosol, "fused_dense_core_vesicles", U)
ready = cell.stock(cytosol, "dense_core_ready_snares", U)
cis = cell.stock(cytosol, "dense_core_cis_snares", U)
release = DenseCoreRelease(
    docked=docked, caps=caps, occupied=occupied, fused=fused, signal=calcium, ready=ready, cis=cis,
)
reset = SnareReuse(nsf=nsf, cis=cis, ready=ready, atp=atp_c, adp=adp_c).named("dense_core_nsf")
parts: tuple[Component, ...] = (release, reset)
start: dict[Stock, Quantity] = {s: 0 * U for s in (docked, caps, occupied, fused, ready, cis)}
