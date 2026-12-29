"""PMID 24816561, human CCDC13 localization and BBS4
recruitment. Resolve movement of the loaded l01_bbs4_satellite
cohort to the centrosome. Compare BBSome closure at matched
CCDC13 and BBS4 with varied DCTN2 supply to dynactin assembly.
Each trip delivers one PCM1 opportunity, one BBS4 and one CCDC13
to the existing localized state. Return intact dynactin including
all four DCTN2. Track one ATP equivalent per transit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_bbs4_satellite import loaded
from runs.contributions.l01_ccdc13 import free, localized
from runs.contributions.l01_pcnt_cep131 import polymer, dynein, dynactin, atp_c, adp_c, phosphate_c
from runs.contributions.l09_turnover import Access


class SatelliteTransit(Component):
    source = (
        "Assume CCDC13 joins the BBS4-bearing satellite before "
        "centripetal transit. Treat dynein as rapidly reusable with "
        "permissive adaptor and 1 U track midpoint, matching CEP131. "
        "Assume unit rate at unit inputs and saturating track. "
        "Resolve location as satellite versus centrosomal occupancy."
    )
    cargo: Stock = reads_amount(U)
    satellite: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transit = parameter(1 / (U * U * U * T), nonnegative=True)
    deliver = cycle(rate=transit * cargo * satellite * motor * atp * track / (1 * U + track),
                    per_cycle=[move(1, satellite, arrived), spend(1, cargo), form(1, released),
                               move(1, atp, adp), form(1, pi)], publish_extent=True)


parts: tuple[Component, ...] = (
    SatelliteTransit(cargo=free, satellite=loaded, motor=dynein, track=polymer,
                     arrived=localized, released=dynactin, atp=atp_c, adp=adp_c, pi=phosphate_c),
    Access(pool=free).named("mobile_ccdc13_access"),
    Access(pool=loaded).named("pcm1_bbs4_dynactin_access"),
)
start: dict[Stock, Quantity] = {}
