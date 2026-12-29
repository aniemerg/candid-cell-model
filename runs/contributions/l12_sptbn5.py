"""Q9NRC6. PMID 23704327 reports beta V homodimerization and
contacts with opsin, MYO7A and kinesin II in retinal work. Test
an ordered handoff in a rod, with RPE pigment inputs off. An
alternative to basal entry, without assuming universal motor use.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.destinations import filament
from runs.contributions.l08_kif3 import motor as kinesin
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_myo7a import motor
from runs.contributions.l12_spata7 import inner, outer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RodHandoff(Component):
    source = (
        "Assume one spectrin dimer, opsin and MYO7A per cohort. "
        "Borrow retinal pigment capture in 1 T at unit partners and "
        "2 T escape. Assume 1 U half access to cortical actin and "
        "permissive axoneme. One effective ATP per motor leg. "
        "Return spectrin and KIF3 rapidly after unloading."
    )
    scaffold: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    myosin: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    tracks: Stock = reads_amount(U)
    kinesin: Stock = reads_amount(U)
    moving: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    handoff = parameter(1 / (U * U * T), nonnegative=True)
    transit = parameter(1 / (U * T), nonnegative=True)
    capture = cycle(rate=binding * scaffold * cargo * myosin,
                    per_cycle=[move(1, cargo, loaded), spend(1, myosin), spend(1, scaffold)])
    escape = cycle(rate=release * loaded,
                   per_cycle=[move(1, loaded, cargo), form(1, myosin), form(1, scaffold)])
    transfer = cycle(rate=handoff * loaded * kinesin * atp * tracks / (1 * U + tracks),
                     per_cycle=[move(1, loaded, moving), form(1, myosin), spend(1, kinesin),
                                move(1, atp, adp), form(1, pi)])
    unload = cycle(rate=transit * moving * atp,
                   per_cycle=[move(1, moving, delivered), form(1, kinesin), form(1, scaffold),
                              move(1, atp, adp), form(1, pi)], publish_extent=True)


free, loaded, moving = (cell.stock(cytosol, key, U) for key in (
    "rod_sptbn5_dimer", "sptbn5_myo7a_opsin", "sptbn5_kif3_opsin",
))
parts: tuple[Component, ...] = (
    RodHandoff(scaffold=free, cargo=inner, myosin=motor, loaded=loaded, tracks=filament,
               kinesin=kinesin, moving=moving, delivered=outer, atp=atp_c, adp=adp_c, pi=phosphate_c),
    Access(pool=loaded).named("rod_myo7a_opsin_access"),
)
# Compare outer opsin and KIF3 availability at fixed SPATA7. Both
# intermediates hold one opsin and two spectrin chains.
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, loaded, moving)}
