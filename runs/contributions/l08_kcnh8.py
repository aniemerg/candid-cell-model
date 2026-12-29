"""Q96L42 RHEA:29463. Optional surface Kv12.1 homotetramers.
PMID 11897058 supports human delayed noninactivating current.
PMC2711382 Fig 1 reports approximately tenfold longer activation
times at 1 mM Zn, half-effects 980 and 900 µM at 0 mV. Approximate
with a common 940 µM midpoint (94 U at ZIP1's 10 µM/U mapping)
and a saturating delay factor 1 + 17.46 Zn/(94 U + Zn).
This gives 10 at 100 U. Use this on forward transitions only,
without inferring native zinc levels or exact dwell times.

Compare pump demand as ZIP4 withdraws zinc under sustained outward
drive. Ignore zinc depletion by rare channels. Count four chains per
tetramer including retirement. Each outward K returns to pump bath.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_kcna5 import Kv15, potassium_in, potassium_out
from runs.contributions.l09_zip4 import outside as zinc
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Kv121(Kv15):
    source = (
        "Use the Kv1.5 delay topology, reverse rates and permeability. "
        "Take both forward rates at 1/T before zinc modulation to "
        "represent slower activation. Keep Kv1.5 retirement and access."
    )
    bath: Stock = reads_amount(U)
    half = parameter(94 * U, within=(0.001, 1000))
    slowing = parameter(17.46, nonnegative=True)
    first = parameter(1 / T, nonnegative=True)
    second = parameter(1 / T, nonnegative=True)
    _delay = 1 + slowing * bath / (half + bath)
    arm = flow(source=Kv15.closed, target=Kv15.primed, rate=first * Kv15.closed / _delay)
    activate = flow(source=Kv15.primed, target=Kv15.conducting, rate=second * Kv15.primed / _delay)


closed, primed, opened = (
    cell.stock(cytosol, "surface_kcnh8_" + state, U) for state in ("closed", "primed", "open")
)
route = Kv121(closed=closed, primed=primed, conducting=opened, inside=potassium_in,
              outside=potassium_out, bath=zinc)
parts: tuple[Component, ...] = (
    route,
    synthesis(closed, 0 * U / T, source="Optional pulse of mature tetramers."),
    *(degradation(state, 0.05 / T, source="Borrow Kv1.5 mean residence of 20 T.")
      for state in (closed, primed, opened)),
)
start: dict[Stock, Quantity] = {closed: 0 * U, primed: 0 * U, opened: 0 * U}
