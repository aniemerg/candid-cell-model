"""Conditional structured cap cohort. Compare completed translation
and competing ribosome use across eIF4H amounts. Bound eIF4A1 cannot
also enter basal helicase recruitment or PDCD4 capture. Count one
of each partner per complex and one ribosome per extra start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l05_cap as cap, translation as tr
from runs.contributions.l05_eif4a import active, recruitment
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AssistedInitiation(Component):
    source = (
        "Q15056 and PMID 22457067, single-molecule eIF4AI/eIF4H "
        "unwinding supports one ATP per cycle. Assume one productive "
        "cycle per start and rapid RNA sampling, no futile repeats. "
        "Assume twice the unassisted initiation coefficient, not a "
        "measured translation gain. Borrow eIF4B 2 T residence and "
        "assume 1 T capture at unit partners. Protect bound helicase."
    )
    helicase: Stock = reads_amount(U)
    accessory: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    licensed: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    gain = parameter(2, nonnegative=True)
    bind = cycle(rate=binding * helicase * accessory,
                 per_cycle=[move(1, helicase, complexed), spend(1, accessory)])
    release = cycle(rate=off * complexed, per_cycle=[move(1, complexed, helicase), form(1, accessory)])
    recruit = cycle(rate=gain * recruitment.efficiency * complexed * licensed * free * atp,
                    per_cycle=[move(1, free, engaged), move(1, atp, adp), form(1, pi)], publish_extent=True)


accessory = cell.stock(cytosol, "free_eif4h", U)
complexed = cell.stock(cytosol, "eif4a1_eif4h", U)
parts: tuple[Component, ...] = (
    AssistedInitiation(helicase=active, accessory=accessory, complexed=complexed,
                       licensed=cap.licensed, free=tr.free, engaged=cap.engaged,
                       atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {accessory: 0 * U, complexed: 0 * U}
