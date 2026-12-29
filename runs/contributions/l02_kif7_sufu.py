"""KIF7 (Q2M1P5) at the ciliary tip docks SUFU-GLI complexes and
speeds their SMO-dependent separation.

PMID 19592253 (Endoh-Yamagami 2009, Kif7 knockout mice and cells):
Kif7 accumulates at the distal tip of the primary cilium when
Hedgehog is present, is needed for efficient Gli3 localization to
cilia in response to Hedgehog, and takes part in signal
transduction and in control of Gli3 repressor formation. The
UniProt record lists the SUFU contact. No affinity or rate.

Consequence. l01_gli2_ift and l12_gli3_ift move SUFU-GLI2 and
SUFU-GLI3 to the tip and split them at a SMO-dependent hazard,
"assuming an organized tip". Here the tip KIF7 of l12_kif7, which
l01_kif7_ift delivers in response to SMO, reversibly docks either
tip complex through SUFU. A docked complex splits faster at the
same ciliary SMO, releasing the GLI activator precursor, SUFU and
KIF7. Other routes changed: KIF7 holding a complex is not free to
occupy microtubule ends, so tip extension and tubulin use shift,
docked SUFU-GLI2 is outside the retrograde return, and SUFU
released at the tip returns to GLI1 retention. Compare released
GLI2 and GLI3, free SUFU and extended tip sites at matched SMO as
KIF7 delivery varies.

Assumed: docking through SUFU for both GLI2 and GLI3, 2 T docked
residence, and a twofold split coefficient that encodes the
direction of the knockout result. The basal role of KIF7 in
repressor processing is not represented. Implemented without
execution.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_gli2_ift import cilium, distal as tip_gli2, occupied, smo, sufu
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_gli3_ift import distal as tip_gli3
from runs.contributions.l12_kif7 import motor as kif7
from runs.contributions.l12_pkd1l1 import tip as free_gli2
from runs.contributions.l12_stk36 import gli3 as free_gli3
from runs.nuclear_inventory import cell


class TipDocking(Component):
    source = (
        "PMID 19592253. Assumed 1/(U T) docking and 0.5/T undocking. "
        "Split at 2/(U T) with free plus engaged ciliary SMO, twice "
        "the undocked coefficient of l01_gli2_ift. One KIF7 per "
        "SUFU-GLI complex. KIF7 returns to the tip pool."
    )
    motor: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    docking = parameter(1 / (U * T), nonnegative=True)
    undocking = parameter(0.5 / T, nonnegative=True)
    off = parameter(2 / (U * T), nonnegative=True)
    dock = cycle(rate=docking * motor * complexed,
                 per_cycle=[move(1, complexed, docked), spend(1, motor)])
    undock = cycle(rate=undocking * docked,
                   per_cycle=[move(1, docked, complexed), form(1, motor)])
    split = cycle(rate=off * docked * (free + engaged),
                  per_cycle=[move(1, docked, released), form(1, inhibitor), form(1, motor)],
                  publish_extent=True)


docked2, docked3 = states = tuple(cell.stock(cilium, name, U) for name in (
    "kif7_tip_sufu_gli2", "kif7_tip_sufu_gli3",
))
parts: tuple[Component, ...] = tuple(
    part for label, complexed, docked, released in (
        ("gli2", tip_gli2, docked2, free_gli2), ("gli3", tip_gli3, docked3, free_gli3),
    ) for part in (
        Access(pool=docked).named("l02b_kif7_tip_sufu_" + label + "_access"),
        TipDocking(motor=kif7, complexed=complexed, docked=docked, free=smo, engaged=occupied,
                   released=released, inhibitor=sufu).named("l02b_kif7_sufu_" + label + "_docking"),
    )
)
# Each docked state counts one KIF7, one SUFU and one GLI chain.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
