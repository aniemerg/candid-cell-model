"""Q13507 RHEA:29671. Human TRPC3, doi:10.1038/16711, direct
diacylglycerol-dependent activation. Use homotetramers as in the
structure study PMID 29726814. Gate with the PLC-derived membrane
1,2-DAG stock rather than droplet or secretory lipids.

Compare Na/K and calcium pump recovery at fixed BDKRB2 input with
and without DGKA turnover. Count closed and conducting channels
together over one stable surface pulse. Sodium and calcium each
move from their respective bath and have no fixed coupling ratio.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_trpc15 import TrpcPulse, sodium_out, sodium_in, bath, calcium
from runs.contributions.l05_bdkrb2 import dag
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Trpc3Pulse(TrpcPulse):
    source = (
        "Borrow TRPC1/C5 effective ion transfer scales and 1 T open "
        "residence at imposed inward drive. Permit reopening. Assume "
        "rapid lipid binding with negligible depletion, half occupancy "
        "at half the reference PIP2 pulse, and 1/T opening there."
    )
    signal: Stock = reads_amount(U)
    opening = parameter(2 / T, nonnegative=True)
    half = parameter(0.5 * U, within=(0.001, 1000))
    gate = flow(source=TrpcPulse.closed, target=TrpcPulse.conducting,
                rate=opening * TrpcPulse.closed * signal / (half + signal))


closed = cell.stock(cytosol, "surface_trpc3_closed", U)
opened = cell.stock(cytosol, "surface_trpc3_open", U)
route = Trpc3Pulse(closed=closed, conducting=opened, signal=dag, na_bath=sodium_out,
                   ca_bath=bath, na=sodium_in, ca=calcium)
# Closed channels are drawn by gating here and by the surface loss added
# with their MeCP2-dependent supply in l07_mecp2_trpc3.
parts: tuple[Component, ...] = (route, Access(pool=closed).named("surface_trpc3_closed_access"))
start: dict[Stock, Quantity] = {closed: 0 * U, opened: 0 * U}
