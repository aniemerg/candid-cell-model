"""Q9Y210 RHEA:29671. Optional TRPC6 surface tetramers.
doi:10.1038/16711 supports direct DAG gating. PMID 20961851 supports
PKC-dependent inhibition via a serine mark. Select membrane PKC delta
as a candidate distinct from nuclear l04_hur_prkcd. Assume one mark
on an open tetramer suffices for closure until the pulse ends.

Compare PMCA demand after the same PLC input with varied available
membrane kinase. Sum closed, open and inhibited channels. A marked
channel retains one phosphate with one ADP produced. Sodium and Ca
move independently from their own baths. No lipid depletion, channel
renewal or voltage feedback during this short surface pulse.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_trpc3 import Trpc3Pulse, dag, sodium_out, sodium_in, bath, calcium
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Trpc6Pulse(Trpc3Pulse):
    source = (
        "Match TRPC3 opening, closure and Na/Ca transfer. Assume rapid "
        "PKC activation with the same DAG midpoint. Mark at 1/T with "
        "unit active enzyme and ATP, comparable to closure. Mg buffered."
    )
    kinase: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    _active = kinase * Trpc3Pulse.signal / (Trpc3Pulse.half + Trpc3Pulse.signal)
    inhibit = cycle(rate=activity * _active * donor * Trpc3Pulse.conducting,
                    per_cycle=[move(1, Trpc3Pulse.conducting, marked), move(1, donor, spent)],
                    publish_extent=True)


closed, opened, marked = (
    cell.stock(cytosol, "surface_trpc6_" + state, U) for state in ("closed", "open", "inhibited")
)
kinase = cell.stock(cytosol, "surface_available_prkcd", U)
route = Trpc6Pulse(closed=closed, conducting=opened, signal=dag, na_bath=sodium_out, ca_bath=bath,
                   na=sodium_in, ca=calcium, kinase=kinase, marked=marked, donor=atp_c, spent=adp_c)
parts: tuple[Component, ...] = (
    route,
    synthesis(kinase, 0 * U / T, source="Optional primed membrane kinase pulse."),
    degradation(kinase, 0.1 / T, source="Assume PRKCE 10 T lifetime."),
)
start: dict[Stock, Quantity] = {closed: 0 * U, opened: 0 * U, marked: 0 * U, kinase: 0 * U}
