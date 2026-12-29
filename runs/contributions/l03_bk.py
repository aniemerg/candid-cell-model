"""Track one optional KCNMA1 cohort under a fixed depolarizing clamp.

Q12791 rows 385548-49 (voltage gating, IDA) and GO:0060072. Review
doi:10.1152/physrev.00049.2009 supports functional alpha tetramers
and convergent voltage and calcium effects. Pool trafficking with
assembly. Assume outward driving force throughout as for GIRK, rapid
calcium equilibration and negligible sequestration of cytosolic signal.
No auxiliary subunits, computed voltage or current calibration.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l10_nak import potassium_in, potassium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BKChannel(Component):
    source = (
        "First-order recruitment of chain equivalents over 1 T. At fixed "
        "voltage choose weak basal opening and saturable enhancement with "
        "half effect at 1 U Ca. Borrow GIRK unit-pool passage 0.1/T to "
        "isolate the gate response. All kinetics are illustrative."
    )
    chain: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    recruitment = parameter(1 / T, nonnegative=True)
    basal = parameter(0.05 / T, nonnegative=True)
    enhancement = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U)
    relaxation = parameter(1 / T, nonnegative=True)
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    assemble = cycle(rate=recruitment * chain * 0.25,
                     per_cycle=[spend(4, chain), form(1, closed)])
    activate = flow(source=closed, target=opened,
                    rate=(basal + enhancement * signal / (half + signal)) * closed)
    deactivate = flow(source=opened, target=closed, rate=relaxation * opened)
    efflux = flow(source=inside, target=outside, rate=permeability * opened * inside,
                  publish_total=True)


chain = cell.stock(cytosol, "kcnma1_alpha", U)
closed = cell.stock(cytosol, "surface_bk_closed", U)
opened = cell.stock(cytosol, "surface_bk_open", U)
channel = BKChannel(chain=chain, closed=closed, opened=opened, signal=calcium,
                    inside=potassium_in, outside=potassium_out)
parts: tuple[Component, ...] = (channel,)
# Add 4 U chain and compare calcium enhancement on and off. Count K
# efflux against two K returned per Na/K pump cycle in the shared cell.
start: dict[Stock, Quantity] = {chain: 0 * U, closed: 0 * U, opened: 0 * U}
