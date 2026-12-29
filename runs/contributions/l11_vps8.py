"""Place a VPS8-sensitive step between beta1 uptake and Commander return.

Internalized beta1 is now early plus recycling-competent. Surface and
talin/ICAP1-bound states remain unchanged. Count ready and cis SNARE sets
together. Reuse the cytosolic NSF/ATP system for reset.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l11_cog import SnareReuse, nsf
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RecyclingEntry(Component):
    source = (
        "Q8N3P4 row 539406 (NAS). doi:10.1038/s41467-018-03226-8 "
        "supports VPS3/VPS8 control of integrin traffic from early to "
        "recycling endosomes. Direct SNARE regulation here is hypothetical. "
        "Use available VPS3/VPS8 units without requiring full CORVET. "
        "Assume stable tether over a pulse. Match l08_ap5 pairing scale "
        "at one U tether. With 0.25 U ready SNAREs, initial 0.5/T "
        "fusion hazard allows depletion before NSF can restore capacity."
    )
    tether: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    cis: Stock = reads_amount(U)
    pairing = parameter(2 / (U * U * T), nonnegative=True)
    fuse = cycle(
        rate=pairing * tether * donor * ready,
        per_cycle=[move(1, donor, target), move(1, ready, cis)], publish_extent=True,
    )


early = cell.stock(cytosol, "early_endosomal_beta1", U)
internal = cell.stock(cytosol, "internalized_beta1_tail", U)
tether = cell.stock(cytosol, "available_vps3_vps8", U)
ready = cell.stock(cytosol, "recycling_endosome_ready_snares", U)
cis = cell.stock(cytosol, "recycling_endosome_cis_snares", U)
entry = RecyclingEntry(tether=tether, donor=early, target=internal, ready=ready, cis=cis)
reuse = SnareReuse(nsf=nsf, cis=cis, ready=ready, atp=atp_c, adp=adp_c).named("beta1_nsf")
parts: tuple[Component, ...] = (entry, reuse)
start: dict[Stock, Quantity] = {
    early: 0 * U, internal: 0 * U, tether: 1 * U, ready: 0.25 * U, cis: 0 * U,
}
