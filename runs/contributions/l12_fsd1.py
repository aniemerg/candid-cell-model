"""Q9BTV5. doi:10.1038/s41467-018-07664-2 Fig 4 in cycling
RPE-1 cells links FSD1-dependent aster anchorage to satellite CEP290
localization without a corresponding change in total CEP290 or PCM1.
Represent a longer satellite visit near an anchored track. No direct
FSD1-CEP290 interaction or obligatory distal transfer inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_cep290 import satellite
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AsterRetention(Component):
    source = (
        "Assume one centrosomal FSD1 anchoring opportunity per "
        "retained satellite unit. Use rapid track binding with the "
        "1 U half scale of l12_c2cd3_capture and a 1 T encounter "
        "at unit inputs on abundant polymer. Assume 2 T protected "
        "residence with faster loss as polymer declines. Release to "
        "the existing satellite state before mobile exchange."
    )
    anchor: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    dispersal = parameter(1 / T, nonnegative=True)
    hold = cycle(rate=capture * anchor * cargo * track / (half + track),
                 per_cycle=[move(1, cargo, retained), spend(1, anchor)], publish_extent=True)
    leave = cycle(rate=(release + dispersal * half / (half + track)) * retained,
                  per_cycle=[move(1, retained, cargo), form(1, anchor)])


free = cell.stock(cytosol, "centrosomal_fsd1", U)
held = cell.stock(cytosol, "fsd1_aster_satellite_cep290", U)
parts: tuple[Component, ...] = (
    AsterRetention(anchor=free, track=polymer, cargo=satellite, retained=held),
    Access(pool=satellite).named("satellite_cep290_access"),
)
# Compare available PCM1 and C2CD3 targeting at equal CEP290 input.
# Include held once each in satellite CEP290, PCM1 and FSD1 totals.
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
