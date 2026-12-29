"""O43896 and PMID 23237952, KIF1C-dependent alpha5beta1 delivery
to trailing adhesions. Use l11_iqsec1's alpha5 assignment only.
Assume a partition between local recycling and directed delivery
after VPS8 transfer. Vary track abundance and compare talin engagement.
One receptor and one motor dimer travel together. No new surface pool.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l08_commander import localized
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_vps8 import internal
from runs.contributions.l12_krit1 import tail
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class IntegrinMotor(Component):
    source = (
        "Match Commander return at unit motor. Assume 1 U track "
        "half-effect and one effective ATP per transport event "
        "as in l12_copi_motor. Allow cargo escape over 4 T if "
        "transport stalls. Merge final fusion with delivery."
    )
    cargo: Stock = reads_amount(U)
    sorter: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    selection = share(cargo, capacity=ceiling * cargo, grant=proportional)
    access = share(motor, capacity=ceiling * motor, grant=proportional)
    departures = share(loaded, capacity=ceiling * loaded, grant=proportional)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.25 / T, nonnegative=True)
    travel = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * sorter * cargo * motor,
                 per_cycle=[move(1, cargo, loaded), spend(1, motor)])
    abort = cycle(rate=off * loaded, per_cycle=[move(1, loaded, cargo), form(1, motor)])
    arrive = cycle(rate=travel * loaded * atp * track / (track + 1 * U),
                   per_cycle=[move(1, loaded, exposed), form(1, motor),
                              move(1, atp, adp), form(1, pi)], publish_extent=True)


motor = cell.stock(cytosol, "active_kif1c_dimers", U)
loaded = cell.stock(cytosol, "kif1c_alpha5_beta1", U)
parts: tuple[Component, ...] = (
    IntegrinMotor(cargo=internal, sorter=localized, motor=motor, loaded=loaded,
                  track=polymer, exposed=tail, atp=atp_c, adp=adp_c, pi=phosphate_c),
    synthesis(motor, 0 * U / T, source="Optional active dimers. Hepatocyte totals do not set this pool."),
    degradation(motor, 0.05 / T, source="Assumed free dimer lifetime 20 T."),
)
start: dict[Stock, Quantity] = {motor: 0 * U, loaded: 0 * U}
