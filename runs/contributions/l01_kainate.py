"""Optional kainate receptor pulse. Compare at equal extracellular drive.

Each heterodimer retains one subunit of each type. Each later state holds
two of each. Opening relocates sodium into the shared pump substrate pool.
The ion count is independent of channel count, with no voltage prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions import l11_copii as coat
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class KainateAssembly(Component):
    source = (
        "CPX-8630 Complex properties allows 2:2 or 3:1 tetramers. "
        "Identifiers Q13002(3), Q16099(2) cannot both apply to one "
        "tetramer. Select 2:2 for equal inputs. PMC8581553 single-molecule "
        "GluK2/K5 results motivate uncertainty, not direct K4 evidence. "
        "Assume heterodimers captured in 1 T at 2 U partners and paired "
        "as in l12_gria4, with negligible turnover before delivery."
    )
    k2: Stock = reads_amount(U)
    k4: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    channel: Stock = reads_amount(U)
    pairing = parameter(0.5 / (U * T), nonnegative=True)
    completion = parameter(0.25 / (U * T), nonnegative=True)
    bind = cycle(rate=pairing * k2 * k4, per_cycle=[spend(1, k2), spend(1, k4), form(1, pair)])
    join = cycle(rate=completion * pair * pair, per_cycle=[spend(2, pair), form(1, channel)])


class KainateGate(Component):
    source = (
        "CPX-8630 Description. Lump repeated glutamate encounters into an "
        "effective 1/T opening hazard under buffered drive. Assume rapid "
        "desensitization relative to recovery, 0.25 T vs 2 T residence. "
        "Ignore calcium and potassium in this sodium tracer. Borrow "
        "l12_gria4 flux scale per open channel. No mapping to milliseconds."
    )
    closed: Stock = reads_amount(U)
    conducting: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    drive = parameter(1 / T, nonnegative=True)
    desensitize = parameter(4 / T, nonnegative=True)
    recovery = parameter(0.5 / T, nonnegative=True)
    conductance = parameter(0.1 / (U * T), nonnegative=True)
    activate = flow(source=closed, target=conducting, rate=drive * closed)
    block = flow(source=conducting, target=inactive, rate=desensitize * conducting)
    reset = flow(source=inactive, target=closed, rate=recovery * inactive)
    influx = flow(source=bath, target=inside, rate=conductance * conducting * bath, publish_total=True)


k2 = cell.stock(cytosol, "er_gluk2", U)
k4 = cell.stock(cytosol, "er_gluk4", U)
pair, er, loaded, outbound, golgi, closed, conducting, inactive = (
    cell.stock(cytosol, "gluk24_" + stage, U)
    for stage in ("pair", "tetramer", "loaded", "outbound", "golgi", "closed", "open", "inactive")
)
assembly = KainateAssembly(k2=k2, k4=k4, pair=pair, channel=er).named("kainate_kainateassembly")
export = coat.Budding(cargo=er, capacity=coat.free, loaded=loaded, outbound=outbound,
                      arrived=golgi).named("gluk24_export")
dispatch = coat.SurfaceDelivery(arrived=golgi, exposed=closed).named("gluk24_dispatch")
gate = KainateGate(closed=closed, conducting=conducting, inactive=inactive, bath=sodium_out, inside=sodium_in)
parts: tuple[Component, ...] = (assembly, export, dispatch, gate)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (k2, k4, pair, er, loaded, outbound, golgi, closed, conducting, inactive)
}
