"""Optional melanosome-forming state, seeded with a finite endosomal cargo.

R03 CPX-5043, HPS1:HPS4 1:1. PMID 23084991 identifies BLOC-3 as GEF for
both RAB32 and RAB38. Dennis et al., J Cell Biol 214:293 (2016), Fig 9
and VAMP7 tubule imaging in mouse melanocytes motivate an indirect effect.
Allow initial delivery without Rab activation, then require active Rab for
return of scarce VAMP7. Hypothesize that human cells use both Rabs for this
step with equal efficiency. No specific cargo, pigmentation or pH inferred.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l10_cyclase import gtp, gdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BlocExchange(Component):
    source = (
        "CPX-5043. Each pre-existing GDP-bound Rab displaces one GDP while "
        "binding one shared GTP. Pool intrinsic and GAP reset, phosphate implicit. "
        "Use l10_cyclase incremental exchange scale and l08_mcc reset rate. "
        "Hold total Rab fixed over this short redistribution."
    )
    gef: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    hydrolysis = parameter(0.25 / T, nonnegative=True)
    load = cycle(
        rate=activity * gef * inactive * donor,
        per_cycle=[move(1, inactive, active), move(1, donor, displaced)],
        publish_extent=True,
    )
    reset = flow(source=active, target=inactive, rate=hydrolysis * active)


class VampCycle(Component):
    source = (
        "One SNARE equivalent follows each cargo unit, then returns empty. "
        "Assume ample BLOC-1 carriers, implicit fusion partners, and a 1 T "
        "timescale per direction at 1 U available SNARE or total active Rab."
    )
    rab32: Stock = reads_amount(U)
    rab38: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    distal: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    fusion = parameter(1 / (U * T), nonnegative=True)
    retrieval = parameter(1 / (U * T), nonnegative=True)
    deliver = cycle(
        rate=fusion * ready * cargo,
        per_cycle=[move(1, ready, distal), move(1, cargo, delivered)],
        publish_extent=True,
    )
    recover = flow(
        source=distal, target=ready, rate=retrieval * (rab32 + rab38) * distal,
        publish_total=True,
    )


melanosome = cell.subject("melanosome", "compartment")
bloc3 = cell.stock(cytosol, "active_bloc3", U)
rab32_gdp = cell.stock(cytosol, "rab32_gdp", U)
rab38_gdp = cell.stock(cytosol, "rab38_gdp", U)
rab32_gtp = cell.stock(melanosome, "rab32_gtp", U)
rab38_gtp = cell.stock(melanosome, "rab38_gtp", U)
ready = cell.stock(cytosol, "endosomal_vamp7", U)
distal = cell.stock(melanosome, "melanosomal_vamp7", U)
cargo = cell.stock(cytosol, "endosomal_pigment_organelle_cargo", U)
delivered = cell.stock(melanosome, "delivered_cargo", U)
supply = synthesis(bloc3, 0 * U / T, source="Pulse without replenishment. Override for continuing assembly.")
loss = degradation(bloc3, 0.1 / T, source="Assume 10 T effective lifetime as for the MCC GEF.")
exchange32 = BlocExchange(gef=bloc3, inactive=rab32_gdp, active=rab32_gtp, donor=gtp,
                          displaced=gdp).named("bloc3_rab32")
exchange38 = BlocExchange(gef=bloc3, inactive=rab38_gdp, active=rab38_gtp, donor=gtp,
                          displaced=gdp).named("bloc3_rab38")
traffic = VampCycle(rab32=rab32_gtp, rab38=rab38_gtp, ready=ready, distal=distal,
                    cargo=cargo, delivered=delivered)
parts: tuple[Component, ...] = (supply, loss, exchange32, exchange38, traffic)
# No melanosome cohort by default. Example pulse in U: 1 BLOC-3, 0.5 each
# GDP-bound Rab, 1 cargo, 0.25 ready VAMP7 so full transfer requires reuse.
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (bloc3, rab32_gdp, rab38_gdp, rab32_gtp, rab38_gtp,
                       ready, distal, cargo, delivered)
}
