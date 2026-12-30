"""Regulation of the ERO1A oxidase supplied by the ER folding clients.

Human Q96HE7 RHEA:59116, PMC4223321 and PMC2937950. Aggregate the
regulatory disulfides as one switch. A free reduced PDI site can activate
one folded enzyme by accepting a regulatory disulfide. Reverse exchange
restrains it again. Catalytic reoxidation is separate, consuming oxygen
and producing one peroxide per PDI disulfide. Use one selected PDI site
per client molecule and assume retained FAD and rapid oxygen equilibration.
PRDX4, GSH reduction and folding draw on the same sites. Kinetics are
illustrative. The order of glycan and switch maturation is assumed.

The two upstream terminal forms already have a loss and an arrival.
They represent restrained enzyme. Keep each form identifiable on return.
Count bound PDI and ERO1A together in any occupied intermediate.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l02_ero1b as er
from runs.contributions.bl_fold_ero1a import folding
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class ERFeedback(Component):
    source = __doc__
    closed: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    activation = parameter(1 / (U * T), nonnegative=True)
    restraint = parameter(1 / (U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    half = parameter(0.5 * U, within=(0.001, 1000))
    activate = cycle(
        rate=activation * closed * reduced,
        per_cycle=[move(1, closed, active), move(1, reduced, oxidized)],
        publish_extent=True,
    )
    restrain = cycle(
        rate=restraint * active * oxidized,
        per_cycle=[move(1, active, closed), move(1, oxidized, reduced)],
        publish_extent=True,
    )
    escape = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * active * reduced,
                 per_cycle=[spend(1, active), move(1, reduced, occupied)])
    unbind = cycle(rate=escape * occupied,
                   per_cycle=[form(1, active), move(1, occupied, reduced)])
    oxidize = cycle(
        rate=turnover * occupied * oxygen / (half + oxygen),
        per_cycle=[form(1, active), move(1, occupied, oxidized), move(1, oxygen, peroxide)],
        publish_extent=True,
    )


parts: tuple[Component, ...] = ()
start: dict[Stock, Quantity] = {}
for label, restrained in zip(("skipped", "glycosylated"), folding.endpoints, strict=True):
    prefix = "er_ero1a_" + label
    active = cell.stock(cytosol, prefix + "_active", U)
    start[active] = 0 * U
    held = cell.stock(cytosol, prefix + "_with_pdi", U)
    start[held] = 0 * U
    parts += (Access(pool=held).named(prefix + "_held_access"),)
    parts += (
        ERFeedback(closed=restrained, active=active, occupied=held, oxygen=er.oxygen,
                   reduced=er.reduced, oxidized=er.oxidized, peroxide=er.peroxide).named(prefix + "_feedback"),
        Access(pool=restrained).named(prefix + "_restrained_access"),
        Access(pool=active).named(prefix + "_active_access"),
        degradation(active, 0.05 / T, source="Assume same lifetime as the restrained form."),
    )
