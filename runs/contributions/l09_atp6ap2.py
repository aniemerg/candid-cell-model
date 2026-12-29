"""PMID 29995586, ER assembly evidence from heterologous complementation
and fly studies. PMID 32165585, rat brain V-ATPase structure. Assume
human V0 retains one ATP6AP1 and one ATP6AP2 anchor through Golgi
processing. Count anchor equivalents, excluding released ectodomains.
Supply finite extra subunits for the l10_rave endosomal population.
Only its mRAVE assembly step creates active pumps. Follow shared ATP
demand and COPII availability. Keep lysosomal reserve supply separate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l10_rave import inactive
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SectorBiogenesis(Component):
    source = (
        "Assume a competent V0 remainder accepts both partners in "
        "one effective 1 T encounter at unit inputs. Use one COPII "
        "slot per sector. Pool Golgi processing and onward delivery "
        "with pairing to a spare V1 at 0.5/T at unit partner, matching "
        "mRAVE association. Both sectors still separate on arrival."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    remainder: Stock = reads_amount(U)
    sector: Stock = reads_amount(U)
    golgi: Stock = reads_amount(U)
    v1: Stock = reads_amount(U)
    matched: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    delivery = parameter(0.5 / (U * T), nonnegative=True)
    complete = cycle(rate=association * first * second * remainder,
                     per_cycle=[move(1, remainder, sector), spend(1, first), spend(1, second)])
    localize = cycle(rate=delivery * golgi * v1,
                     per_cycle=[move(1, golgi, matched), spend(1, v1)], publish_extent=True)


first, second, remainder, sector, loaded, outbound, golgi, v1 = (
    cell.stock(cytosol, name, U) for name in (
        "er_atp6ap1", "er_atp6ap2", "er_v0_without_ap1_ap2", "er_complete_v0",
        "copii_v0", "outbound_v0", "golgi_v0", "spare_endosomal_v1",
    )
)
parts: tuple[Component, ...] = (
    SectorBiogenesis(first=first, second=second, remainder=remainder, sector=sector,
                     golgi=golgi, v1=v1, matched=inactive),
    Budding(cargo=sector, capacity=free, loaded=loaded, outbound=outbound,
            arrived=golgi).named("atp6ap2_v0_export"),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (first, second, remainder, sector, loaded, outbound, golgi, v1)
}
