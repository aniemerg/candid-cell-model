"""Optional developmental PRC2 occupancy of the existing CDH1 promoter.

R-HSA-9764930 identifies human EZH2-PRC2 at CDH1 by ChIP. PMC2493371
Fig 1 supports a Suz12 requirement in Snail1-positive mouse embryo
territories. Extrapolate only to a permissive developmental context,
off by default. Keep recruitment competence separate from ZEB2 abundance.
The coarse promoter is either transcription-eligible, ZEB2-bound or
PRC2-occupied. Mutual exclusion and complete suppression while occupied
are assumptions. The companion methylation step can prolong suppression.

Compare recruitment fractions 0 and 1. The occupied fraction removes
equal amounts of free assembled PRC2 and promoter from circulation until
release. Remaining sites feed l04_zeb2 transcription and l05_mir10b export.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l04_zeb2 import vacant
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import bound2, cell, nucleus


class CadherinPolycomb(Component):
    source = (
        "R-HSA-9764930. Assume one assembled writer per competent promoter. "
        "Borrow l04_nkx28 encounter and release scales, 2 T mean occupancy. "
        "Recruitment fraction absorbs local tethering and accessibility."
    )
    promoter: Stock = reads_amount(U)
    writer: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    competence = parameter(0, nonnegative=True)
    encounter = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(
        rate=competence * encounter * promoter * writer,
        per_cycle=[spend(1, promoter), spend(1, writer), form(1, occupied)],
        publish_extent=True,
    )
    leave = cycle(
        rate=release * occupied,
        per_cycle=[spend(1, occupied), form(1, writer), form(1, promoter)],
    )


occupied = cell.stock(nucleus, "cdh1_ezh2_prc2", U)
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=vacant).named("cdh1_promoter_access"),
    CadherinPolycomb(promoter=vacant, writer=bound2, occupied=occupied),
)
start: dict[Stock, Quantity] = {occupied: 0 * U}
