"""Kinesin-1 carries an interior insulin granule reserve to the periphery.

Supply an interior reserve pulse together with microtubule polymer.
Compare sustained cortical arrival and insulin release with mobile
kinesin-1 present or absent at fixed MYRIP, MYO5A and calcium. Granules
already peripheral or cortical do not need the motor. Count one insulin
equivalent through interior, motor-bound, peripheral and cortical
states, and the motor once in mobile plus granule-bound.
Implemented without execution. No behavior here has been exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_ins_granule import cargo as peripheral
from runs.contributions.l01_syne4 import mobile
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GranuleMicrotubuleTransit(Component):
    source = (
        "R-HSA-265160 catalyst set kinesin-1 heavy chains including "
        "KIF5A Q12840 and KIF5C O60282. PMID 12356920 (measured, "
        "clonal beta-cells): of several kinesins only conventional "
        "kinesin heavy chain was found on purified insulin vesicles, "
        "a dominant-negative motor domain blocked all vesicle "
        "movements faster than 0.4 micrometer/s and strongly "
        "inhibited sustained but not acute glucose-stimulated "
        "secretion, and ATP raised vesicle movement dose-dependently "
        "in permeabilized cells. PMID 16714477 reviews the vesicle "
        "cycle. Use the shared l01_syne4 mobile kinesin-1 pool with "
        "no isoform assignment and no second motor supply. Assume one "
        "motor per granule, 1/(U T) loading and the l12_kif5c travel "
        "law, one lumped ATP per completed trip, linear in ATP and "
        "saturating in l06_ift74 polymer at 1 U. Deliver into the "
        "l01_ins_granule mature pool, read here as peripheral "
        "granules awaiting Rab27A and MYRIP capture. The motor "
        "returns on arrival and is protected while bound. No "
        "distance, step count or velocity is inferred. The reserve "
        "is an optional input, its size in a beta cell is not set."
    )
    reserve: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    travel = parameter(1 / (U * T), nonnegative=True)
    load = cycle(rate=capture * motor * reserve,
                 per_cycle=[move(1, reserve, loaded), spend(1, motor)])
    deliver = cycle(rate=travel * loaded * atp * track / (track + 1 * U),
                    per_cycle=[move(1, loaded, arrived), form(1, motor),
                               move(1, atp, adp), form(1, pi)], publish_extent=True)


reserve = cell.stock(cytosol, "beta_granule_interior_insulin", U)
loaded = cell.stock(cytosol, "beta_granule_kinesin1_insulin", U)
parts: tuple[Component, ...] = (
    GranuleMicrotubuleTransit(reserve=reserve, motor=mobile, track=polymer, loaded=loaded,
                              arrived=peripheral, atp=atp_c, adp=adp_c,
                              pi=phosphate_c).named("l11_kif5_insulin_granule_transit"),
)
start: dict[Stock, Quantity] = {reserve: 0 * U, loaded: 0 * U}
