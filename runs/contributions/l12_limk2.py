"""P53671 RHEA:17989. Active LIMK2 input in a cortical pulse.

PMID 11171090 reports ROCK activation at Thr505 and Ser3 transfer
to both cofilin and ADF, with substrate preferences differing from
LIMK1. Supply inactive enzyme for l12_rock2 or a separate preactivated
pulse. Treat human destrin (DSTN)
as the alternative ADF substrate. Limit the comparison to early
phosphorylation without extrapolating filament activity of destrin.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_tesk1 import cofilin, marked
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class KinasePartition(Component):
    source = (
        "Assume equal occupancy weights and a common 1 U half-scale "
        "at permissive Mg. Select 2/T catalytic turnover at unit ATP "
        "to match TESK1 at unit cofilin without ADF. Use existing "
        "LIMK1 cofilin allocation and SSH1L cofilin recovery. Leave "
        "ADF recovery outside the pulse. Protons buffered."
    )
    active: Stock = reads_amount(U)
    cofilin: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    adf: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    turnover = parameter(2 / (U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    _rate = turnover * active * atp / (half + cofilin + adf)
    mark_cofilin = cycle(rate=_rate * cofilin,
                         per_cycle=[move(1, cofilin, marked), move(1, atp, adp)], publish_extent=True)
    mark_adf = cycle(rate=_rate * adf,
                     per_cycle=[move(1, adf, modified), move(1, atp, adp)], publish_extent=True)


inactive = cell.stock(cytosol, "inactive_limk2", U)
active = cell.stock(cytosol, "limk2_pthr505", U)
adf = cell.stock(cytosol, "unmodified_dstn", U)
modified = cell.stock(cytosol, "dstn_pser3", U)
reaction = KinasePartition(active=active, cofilin=cofilin, marked=marked, adf=adf,
                           modified=modified, atp=atp_c, adp=adp_c)
# Hold the activated cohort stable over a short pulse relative to kinase
# turnover. Compare cofilin-dependent ACTB loss with varying total DSTN.
parts: tuple[Component, ...] = (reaction,)
start: dict[Stock, Quantity] = {inactive: 0 * U, active: 0 * U, adf: 0 * U, modified: 0 * U}
