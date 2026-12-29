"""P18754. Chromatin Ran exchange releases TPX2 for spindle assembly.

PMID 11163242, M-phase extract experiments. Transfer to a mitotic
window with exposed chromatin using l08_rcc1 instead of interphase
nuclear Ran. No spatial gradient resolved. Allow KPNB1 to join the
unphosphorylated importin-alpha cargo before GM130 pathway priming.
Ran-GTP binding releases TPX2 and an autoinhibited alpha subunit.
Reuse soluble RanBP1 and RanGAP for reset after beta displacement.

Vary exposed RCC1 at matched Ran-GDP and inhibited TPX2. Compare
augmin branch recruitment with TPX2-AURKA assembly. Count one TPX2
in each inhibited carrier, one KPNB1 in loaded and returning states
and one GTP-Ran until reset. Use the original RCC1 lifetime since
nondividing hepatocyte turnover does not calibrate this interval.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l08_ranbp1 as reset
from runs.contributions.l01_golga2 import held, partner
from runs.contributions.l06_parp16 import target
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l08_rcc1 import loaded
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class KpnbCapture(BAF45Binding):
    source = "Assume 1/(U T) binding and 2 T residence before Ran engagement."


class SpindleRelease(Component):
    source = (
        "Assume 1 T unit-input displacements as for l08_ran_nup. Lump "
        "alpha autoinhibition into release and allow rapid transfer to "
        "RanBP1 with KPNB1 recovery. Ignore alpha reuse in this pulse."
    )
    masked: Stock = reads_amount(U)
    ran: Stock = reads_amount(U)
    alpha: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    returning: Stock = reads_amount(U)
    bp: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    unmask = cycle(rate=k * ran * masked,
                   per_cycle=[move(1, ran, returning), move(1, masked, cargo), form(1, alpha)],
                   publish_extent=True)
    strip = cycle(rate=k * returning * bp,
                  per_cycle=[move(1, returning, pair), spend(1, bp), form(1, beta)])


masked, alpha, returning = states = tuple(cell.stock(cytosol, key, U) for key in (
    "mitotic_kpnb1_importin_alpha_tpx2", "spent_mitotic_importin_alpha", "mitotic_kpnb1_ran_gtp",
))
parts: tuple[Component, ...] = (
    KpnbCapture(scaffold=held, partner=target, assembled=masked),
    RemodelerAccess(pool=held).named("spindle_importin_alpha_access"),
    RemodelerAccess(pool=masked).named("spindle_kpnb1_tpx2_access"),
    SpindleRelease(masked=masked, ran=loaded, alpha=alpha, beta=target, cargo=partner,
                   returning=returning, bp=reset.bp, pair=reset.pair),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
