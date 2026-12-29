"""Q99469. STAC (Stac1) escorts reserve Cav3.2 to the surface ready pool.

PMID 27149520: Stac1 binds the amino-terminal region of Cav3.2,
strongly raises channel protein at the cell surface and with it the
T-type current. No fold value or gating change is reported in the
abstract. The queue reference PMID 29078335 covers the tandem SH3
contact with the II-III linker of CaV1.1 and CaV1.2. The CaV1.2 hold
is already coded for STAC2 in l08_stac2 and is not repeated for this
paralog. CaV1.1 surface expression rests on Stac3.

The cargo is the Cav3.2 channel. l08_cav32 had surface channels and
no delivery. An optional intracellular reserve now reaches
l08_cav32.ready by a slow unassisted route or, bound 1:1 to free
STAC, by a faster one that frees STAC at insertion. Once ready the
channels open, pass bath calcium under the zinc term, inactivate and
can be taken by the l02_cav3 scaffold, all from existing code.
Compare calcium entry and pump recovery at equal reserve and bath
across STAC supply.

Whether Stac1 acts on forward traffic or on retention is not
resolved. Forward escort is the assumed form. No retrieval of
surface channels is added. Count one pore chain per reserve, escort
or surface state and STAC in free and escort. Implemented without
execution, illustrative U,T scale.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l08_cav32 import ready as surface
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class StacEscort(Component):
    source = (
        "PMID 27149520 gives the contact and direction only. "
        "Assumed: unassisted insertion at 0.1/T, 1 T capture at unit "
        "STAC with 2 T residence, and 1 T assisted insertion, so "
        "1 U STAC raises delivery severalfold for 'strongly'. The "
        "rates absorb ER exit, Golgi transit and any surface "
        "stabilization."
    )
    escort: Stock = reads_amount(U)
    reserve: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    basal = parameter(0.1 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    delivery = parameter(1 / T, nonnegative=True)
    insert = flow(source=reserve, target=exposed, rate=basal * reserve, publish_total=True)
    bind = cycle(rate=capture * escort * reserve,
                 per_cycle=[move(1, reserve, pair), spend(1, escort)])
    unbind = cycle(rate=off * pair, per_cycle=[move(1, pair, reserve), form(1, escort)])
    deliver = cycle(rate=delivery * pair,
                    per_cycle=[move(1, pair, exposed), form(1, escort)], publish_extent=True)


free, reserve, pair = states = tuple(cell.stock(cytosol, name, U) for name in (
    "free_stac1", "intracellular_cav32_reserve", "stac1_cav32_in_transit"))
parts: tuple[Component, ...] = (
    StacEscort(escort=free, reserve=reserve, pair=pair, exposed=surface).named(
        "l08b_stac1_cav32_escort"),
    # Capture and loss draw on free STAC. Surface ready Cav3.2 is only
    # added to here and keeps its l02_cav3 policy.
    Access(pool=free).named("l08b_stac1_free_access"),
    synthesis(free, 0 * U / T, source="Optional STAC supply, no message modeled."),
    degradation(free, 0.1 / T, source="Borrow the STAC2 free lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
