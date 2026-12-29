"""Compare an added SLC35A3 cohort at fixed background exchange.

Keep l11_slc35a5.carriers as unassigned background excluding this
pulse. Compare LFNG extension and MGAT4B substrate availability with
equal Golgi UMP. One uridyl group moves each way, one GlcNAc enters.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_dolichol import ump
from runs.contributions.l02_glycan import donor
from runs.contributions.l11_slc35a5 import counter, lumen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GlcnacExchange(Component):
    source = (
        "Q9Y2D2 RHEA:72695 PMID 10393322 human UDP-GlcNAc transport, "
        "PMID 31118275 reconstituted mouse antiport. Assume obligate "
        "1:1 exchange and net import under lumenal donor consumption. "
        "Use independent 1 U half-responses and 4/T maximum to match "
        "the unit-input SLC35A5-assisted background. No exclusive "
        "channeling to branching enzymes. Share UMP under l01_slc35d4."
    )
    carrier: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    incoming: Stock = reads_amount(U)
    counterion: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    turnover = parameter(4 / T, nonnegative=True)
    exchange = cycle(
        rate=turnover * carrier * substrate / (1 * U + substrate) * counterion / (1 * U + counterion),
        per_cycle=[move(1, substrate, incoming), move(1, counterion, released)], publish_extent=True,
    )


active = cell.stock(cytosol, "golgi_active_slc35a3", U)
route = GlcnacExchange(carrier=active, substrate=donor, incoming=lumen, counterion=counter, released=ump).named("slc35a3_glcnacexchange")
supply = synthesis(active, 0 * U / T, source="Optional cohort beyond existing carrier capacity.")
loss = degradation(active, 0.1 / T, source="Borrow SLC35A5 illustrative 10 T residence.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 0 * U}
