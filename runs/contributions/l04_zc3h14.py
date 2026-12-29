"""PMID 27563065. Human cell data support nuclear ZC3H14 action on
ATP5G1 (ATP5MC1) and UPF1-dependent loss after defective processing.
Model a susceptible precursor cohort. Assume productive processing
while captured or slower basal maturation, competing with aberrant
export to surveillance. No specific intron or retained EJC inferred.
Route both outcomes through TAP. Count one RNA across precursor,
held, released, TAP-bound and cytosolic forms through surveillance.

At matched precursor and TAP compare ZC3H14 pulses for ribosome use
and c8 ring completion. Treat mature template as stable, mitochondrial
import, presequence removal and membrane insertion as permissive.
Each completed chain supplies one subunit, eight per assembled rotor.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import l04_adar2 as export, l03_atp5mc1 as rotor, l10_upf3b as nmd, translation as tr
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class RotorMessage(Component):
    source = (
        "Assume basal and faulty processing each 0.5/T. At unit factor "
        "add a 1/T commitment to productive release after a 1 T dwell."
    )
    factor: Stock = reads_amount(U)
    pre: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    faulty: Stock = reads_amount(U)
    basal = parameter(0.5 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    ordinary = flow(source=pre, target=mature, rate=basal * pre)
    fail = flow(source=pre, target=faulty, rate=basal * pre)
    bind = cycle(rate=capture * factor * pre, per_cycle=[move(1, pre, held), spend(1, factor)])
    release = cycle(rate=transit * held, per_cycle=[move(1, held, mature), form(1, factor)])


factor, pre, held, mature, faulty, loaded, aberrant = (
    cell.stock(nucleus, name, U) for name in (
        "zc3h14", "atp5mc1_pre", "zc3h14_atp5mc1", "atp5mc1_processed",
        "atp5mc1_faulty", "tap_atp5mc1", "tap_atp5mc1_faulty",
    )
)
message = cell.stock(cytosol, "atp5mc1_mrna", U)
busy = cell.stock(cytosol, "atp5mc1_ribosomes", U)
parts: tuple[Component, ...] = (
    Access(pool=pre).named("atp5mc1_pre_access"),
    # l01_zc3h14_hook2 also draws this pool, into the cytoplasm.
    Access(pool=factor).named("nuclear_zc3h14_access"),
    RotorMessage(factor=factor, pre=pre, held=held, mature=mature, faulty=faulty),
    export.HostDelivery(nuclear=mature, receptor=export.tap.pair, loaded=loaded,
                        message=message).named("atp5mc1_export"),
    export.HostDelivery(nuclear=faulty, receptor=export.tap.pair, loaded=aberrant,
                        message=nmd.message).named("atp5mc1_surveillance"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=rotor.subunit).named("atp5mc1_translation"),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (factor, pre, held, mature, faulty, loaded, aberrant, message, busy)
}
