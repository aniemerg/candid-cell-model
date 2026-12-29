"""Couple a finite exchangeable Cu(I) pulse to shared cytosolic ATP demand.

R03 O00244, IDA rows 13084 and 13089 (copper chaperone and Cu(I) binding)
and TAS row 13097 (cytosol). Track a stable, reduced ATOX1 cohort through a
4 T pulse. The donor represents buffered Cu equivalents, never aqueous free
copper. Product counts delivery across the ATP7B boundary in cytosol-indexed
units. Lumenal processing and further trafficking are outside this balance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CopperDelivery(Component):
    source = (
        "PMC5672040, microsomal human ATP7B ATPase assays support stimulation "
        "by Cu-loaded ATOX1. Lump handoff and transport into one productive "
        "event per ATP with immediate ATOX1 reuse. Assume tight capture and "
        "no reverse transfer on this interval. Ignore basal ATPase activity "
        "and multiple regulatory metal sites. Coupling ratio is illustrative."
    )
    donor: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    pump: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    # At 1 U each, allow ~1 T for loading and ~2 T for delivery before
    # competition for ATP. No mapping from microsomal concentrations to U.
    capture = parameter(1 / (U * T), nonnegative=True)
    transport = parameter(0.5 / (U * U * T), nonnegative=True)
    load = cycle(
        rate=capture * donor * apo,
        per_cycle=[spend(1, donor), spend(1, apo), form(1, loaded)],
    )
    deliver = cycle(
        rate=transport * loaded * pump * atp,
        per_cycle=[spend(1, loaded), form(1, apo), form(1, delivered),
                   spend(1, atp), form(1, adp), form(1, pi)],
        publish_extent=True,
    )


donor = cell.stock(cytosol, "buffered_cu_i", U)
apo = cell.stock(cytosol, "apo_atox1", U)
loaded = cell.stock(cytosol, "cu_atox1", U)
delivered = cell.stock(cytosol, "cu_delivered_by_atp7b", U)
pump = cell.stock(cytosol, "active_atp7b_cytosolic_face", U)
delivery = CopperDelivery(
    donor=donor, apo=apo, loaded=loaded, pump=pump, delivered=delivered,
    atp=atp_c, adp=adp_c, pi=phosphate_c,
)
supply = synthesis(pump, 0.1 * U / T, source="Effective ATP7B insertion balancing loss at 1 U.")
loss = degradation(pump, 0.1 / T, source="Assume 10 T active lifetime as in l10_nak.")
parts: tuple[Component, ...] = (delivery, supply, loss)
# Add 1 U buffered Cu to compare ATP competition at different apo starts.
# Donor + loaded + delivered conserves Cu. Apo + loaded conserves ATOX1.
# Empty tracer pools make no claim about endogenous copper or flux.
start: dict[Stock, Quantity] = {
    donor: 0 * U, apo: 1 * U, loaded: 0 * U, delivered: 0 * U, pump: 1 * U,
}
