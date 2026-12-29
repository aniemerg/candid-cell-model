"""P56192, PMID 10791971. Human MARS1 relocalizes to nucleoli in
proliferative contexts and supports rRNA synthesis. Use reversible
partitioning of accessible MARS1, with release from the multisynthetase
complex and import machinery implicit. Do not move intact complexes.
Compare Met-tRNA production and 47S completion at matched cytosolic
supply with redistribution off and on. MARS1 changes compartment
without duplication. Existing turnover acts on cytosolic protein.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l07_sl1 as pol
from runs.contributions.l05_bhmt2 import mars1
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class MarsPartition(Component):
    source = (
        "Assume import at one quarter the return rate in a growth "
        "context, 1 T residence. Place support at recruitment as "
        "a proxy for net transcription, without claiming direct SL1 "
        "contact. Assume half of basal loading added at saturation "
        "and half response at 0.25 U nucleolar MARS1."
    )
    cytosolic: Stock = reads_amount(U)
    nucleolar: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    polymerase: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    growth = parameter(0, within=(0, 1))
    entry = parameter(0.25 / T, nonnegative=True)
    exit_rate = parameter(1 / T, nonnegative=True)
    gain = parameter(0.5, nonnegative=True)
    enter = flow(source=cytosolic, target=nucleolar, rate=growth * entry * cytosolic)
    return_to_cytosol = flow(source=nucleolar, target=cytosolic, rate=exit_rate * nucleolar)
    recruit = cycle(
        rate=pol.sl1.loading * polymerase * ac.recruitable.of(ready, opened, closed)
             * gain * nucleolar / (0.25 * U + nucleolar),
        per_cycle=[spend(1, ready), spend(1, polymerase), form(1, occupied)], publish_extent=True,
    )


nucleolar = cell.stock(nucleus, "nucleolar_mars1", U)
parts: tuple[Component, ...] = (
    Access(pool=mars1).named("cytosolic_mars1_access"),
    MarsPartition(cytosolic=mars1, nucleolar=nucleolar, ready=pol.sl1_ready, polymerase=pol.pol1_free,
                  occupied=pol.pic, opened=ac.opened, closed=ac.closed),
)
start: dict[Stock, Quantity] = {nucleolar: 0 * U}
