"""Q96GE6 isoform 1. PMID 32209652 supports CALML4 binding the
MYO7B neck and efficient targeting of intermicrovillar adhesion
components in brush-border cells. Follow only this assisted cohort,
with CDHR2 and accessory proteins supplied as an intact cargo.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.destinations import filament
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MicrovillarDelivery(Component):
    source = (
        "Assume one limiting light chain per motor unit, other light "
        "chains permissive. Reserve one cortical ACTB contact during "
        "transit as in the ZO-1 contact model. Choose 1 T encounters "
        "at unit partners, 2 T light-chain residence before capture "
        "and 1 T trip at unit ATP. Charge one ATP budget per trip. "
        "Assume motor retained with tip cargo over this assembly pulse."
    )
    motor: Stock = reads_amount(U)
    light: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    moving: Stock = reads_amount(U)
    tip: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    travel = parameter(1 / (U * T), nonnegative=True)
    load = cycle(rate=bind * motor * light,
                 per_cycle=[move(1, motor, ready), spend(1, light)])
    release = cycle(rate=off * ready, per_cycle=[move(1, ready, motor), form(1, light)])
    engage = cycle(rate=capture * ready * cargo * track,
                   per_cycle=[move(1, ready, moving), spend(1, cargo), spend(1, track)])
    deliver = cycle(rate=travel * moving * atp,
                    per_cycle=[move(1, moving, tip), move(1, atp, adp), form(1, pi), form(1, track)],
                    publish_extent=True)


motor, light, ready, cargo, moving, tip = (
    cell.stock(cytosol, name, U) for name in (
        "available_myo7b", "available_calml4", "myo7b_calml4", "basal_cdhr2_cargo",
        "actb_myo7b_calml4_cdhr2", "tip_myo7b_calml4_cdhr2",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=motor).named("myo7b_access"),
    # MYO7A in l02_myo7a_calml4 loads the same light chain.
    Access(pool=light).named("calml4_light_chain_access"),
    Access(pool=ready).named("myo7b_calml4_access"),
    MicrovillarDelivery(motor=motor, light=light, ready=ready, cargo=cargo, track=filament,
                        moving=moving, tip=tip, atp=atp_c, adp=adp_c, pi=phosphate_c),
    synthesis(motor, 0 * U / T, source="Optional intestinal MYO7B pulse."),
    degradation(motor, 0.01 / T, source="Borrow l12_myo5c slow free motor loss."),
)
# Vary CALML4 and compare MYO1A cortical capture at finite ACTB.
# Only moving retains ACTB. Moving and tip hold motor, light and cargo.
start: dict[Stock, Quantity] = {s: 0 * U for s in (motor, light, ready, cargo, moving, tip)}
