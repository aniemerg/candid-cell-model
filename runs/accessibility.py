"""SC02 pooled chromatin access and Pol II use in the same nucleus.

R03 packet fields below motivate directions only. All rates and pools are
synthetic. Access partitions chromatin independently of histone state. These
are population averages without site matching. GBAF ATP supply and
most elongation factors are implicit. Reading a signal does not sequester it.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, flow, function, parameter, proportional, reads_amount, share,
)
from runs.contributions.l07_cdk9 import active_t2b, t2b_fraction
from runs.contributions.l07_pbaf import PBAFOpening, gbaf, pbaf
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l07_mediator import core as free_mediator
from runs.nuclear_inventory import acetylated, brd4_bound, cell, h2aub, nucleus


class Opening(Component):
    """Model BRD4 as optional help for acetyl-directed GBAF activity."""

    source = (
        "CPX-4207 Description (ECO:0005547, inferred). BRD9 targets marks "
        "including H3K27ac. BRD4 may aid recruitment in some contexts. "
        "Assume net opening and omit other recruitment paths."
    )
    acetyl: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    relative = parameter(1 / U, nonnegative=True)
    recruited: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)

    activity = parameter(0.4 / (U * T), nonnegative=True)
    aid = parameter(2 / U, nonnegative=True)
    remodel = flow(
        source=closed, target=opened,
        rate=activity * relative * enzyme * acetyl * closed * (1 + aid * recruited),
        publish_total=True,
    )


class Compaction(Component):
    source = (
        "CPX-7544 and CPX-2601 Description (ECO:0005547, inferred) associate "
        "PRC1 with H2AK119ub and compaction. Use H2AK119ub as a proxy for "
        "PRC1 action without claiming direct causation or a second ligase."
    )
    ubiquitinated: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)

    activity = parameter(0.5 / (U * T), nonnegative=True)
    # Open chromatin is drawn on by this compaction, by Pausing below and, since
    # R-HSA-2514854 was wired, by the CDK1-activated condensin I of
    # l10_condensin_i. It had no allocation policy; it gets its one here, on the
    # component that declares opened as its own field and already moves it, with
    # a synthetic 2/T ceiling matching the Access default used elsewhere.
    limit = parameter(2 / T, nonnegative=True)
    allocation = share(opened, capacity=limit * opened, grant=proportional)
    compact = flow(
        source=opened, target=closed, rate=activity * ubiquitinated * opened,
        publish_total=True,
    )


@function(units_of="free")
def recruitable(free: Quantity, opened: Quantity, closed: Quantity) -> Quantity:
    """Assume uniform sampling. A known empty pool offers no access."""
    total = opened + closed
    return free * (opened / total) if total.value else 0 * U


class Pausing(Component):
    source = (
        "CPX-891 Description (DSIF, physical interaction evidence ECO:0000353) "
        "describes promoter-proximal pausing with NELF. Lump recruitment, "
        "initiation and entry into the pause. Assume access gates entry only."
    )
    closed: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    paused: Stock = reads_amount(U)

    # Rapid promoter reuse. At 1 U free core recover the prior loading rate.
    mediator: Stock = reads_amount(U)
    per_core = parameter(1 / U, nonnegative=True)
    loading = parameter(1 / T, nonnegative=True)
    pause = flow(
        source=free, target=paused, rate=loading * per_core * mediator * recruitable.of(free, opened, closed),
        publish_total=True,
    )


class Elongation(Component):
    source = (
        "BRD4 O60885 rows 61052 (P-TEFb binding), 61069 (positive regulation "
        "of Pol II elongation), CPX-891 Description (possible P-TEFb-mediated "
        "pause release). Assume recruited BRD4 enhances basal release. "
        "Recycle Pol II after a lumped productive interval without counting RNA."
    )
    recruited: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    paused: Stock = reads_amount(U)
    productive: Stock = reads_amount(U)

    # CPX-322. Lump phosphorylation and release into one low-substrate
    # step with buffered ATP. See l07_cdk9 for the reference partition.
    kinase: Stock = reads_amount(U)
    relative_activity = parameter(1 / U, nonnegative=True)
    basal = parameter(0.2 / T, nonnegative=True)
    enhancement = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(0.5 / T, nonnegative=True)
    release = flow(
        source=paused, target=productive,
        rate=(basal * ((1 - t2b_fraction) + relative_activity * kinase)
              + enhancement * recruited) * paused,
        publish_total=True,
    )
    recycle = flow(
        source=productive, target=free, rate=turnover * productive, publish_total=True,
    )


closed = cell.stock(nucleus, "closed_chromatin", U)
opened = cell.stock(nucleus, "open_chromatin", U)
free = cell.stock(nucleus, "free_pol_ii", U)
paused = cell.stock(nucleus, "paused_pol_ii", U)
productive = cell.stock(nucleus, "productive_pol_ii", U)

opening = Opening(enzyme=gbaf, acetyl=acetylated, recruited=brd4_bound, closed=closed, opened=opened)
compaction = Compaction(ubiquitinated=h2aub, closed=closed, opened=opened)
pausing = Pausing(closed=closed, opened=opened, free=free, paused=paused, mediator=free_mediator)
elongation = Elongation(
    recruited=brd4_bound, free=free, paused=paused, productive=productive, kinase=active_t2b,
)

neuronal_opening = PBAFOpening(
    enzyme=pbaf, closed=closed, opened=opened, atp=atp_c, adp=adp_c, phosphate=phosphate_c,
)
parts: tuple[Component, ...] = (opening, compaction, pausing, elongation, neuronal_opening)
start: dict[Stock, Quantity] = {
    closed: 4 * U, opened: 0 * U, free: 1 * U, paused: 0 * U, productive: 0 * U,
}
