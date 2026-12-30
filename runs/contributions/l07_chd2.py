"""ATP-dependent H3.3 deposition during productive transcription.

Human occupancy data (PMID 25621013) show lower H3.3 at active regions
after CHD2 depletion. Assume remodeling facilitates deposition from the
existing HIRA-bound cohort at available sites. Direct CHD2-HIRA binding
is unnecessary. Productive Pol II proxies active loci. This route competes
with basal handoff and returns HIRA for recapture, potentially shifting
H3.3 away from DAXX. Both routes expose the same downstream K9 substrate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions.l07_daxx import hira, hira_bound, k9_free
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Chd2Deposition(Component):
    source = (
        "O14647 RHEA:13065. One ATP per dimer is a minimum motor cost, "
        "with rapid nucleotide exchange as in CHD7. Assume basal HIRA "
        "delivery scale 1/T at unit motor and saturating ATP and Pol II, "
        "with 1 U illustrative half-saturation for each."
    )
    motor: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    deposited: Stock = reads_amount(U)
    pol: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    deliver = cycle(
        rate=k * motor * loaded * (pol / (pol + 1 * U)) * (atp / (atp + 1 * U)),
        per_cycle=[move(1, loaded, free), form(1, deposited), move(1, atp, adp), form(1, pi)],
        publish_extent=True,
    )


motor = cell.stock(nucleus, "active_chd2", U)
parts: tuple[Component, ...] = (
    Chd2Deposition(motor=motor, loaded=hira_bound, free=hira, deposited=k9_free,
                   pol=ac.productive, atp=atp_c, adp=adp_c, pi=phosphate_c),
    RemodelerAccess(pool=hira_bound).named("hira_h33_delivery_access"),
    synthesis(motor, 0.05 * U / T, source="Assume balanced arrival at unit motor."),
    degradation(motor, 0.05 / T, source="Illustrative 20 T lifetime. No mapping of hepatocyte hours to T."),
)
start: dict[Stock, Quantity] = {motor: 1 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_chd2 = measured_lifetime("CHD2", motor)
parts = life_chd2.renew(parts)
start.update(life_chd2.start)
