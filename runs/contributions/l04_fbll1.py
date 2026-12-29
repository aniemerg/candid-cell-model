"""Conditional box C/D labeling of early nuclear rRNA.

CPX-26377 Description and inferred roster (ECO:0005547) suggest rRNA
modification. Count active particles, each containing two FBLL1 subunits.
PMID 39570315 shows neuronal enrichment and GAP43 mRNA modification, not
specificity for this rRNA cohort. Hence track only an explicitly supplied
guide-competent cohort, initially absent. Endogenous activity is unknown.

Assume one accessible ribose site in the future small subunit per pre-A1
particle. Labels move at the same hazards as bulk through cleavage and
release. Do not add rRNA or assume a change to cleavage. Each label costs
one shared nuclear SAM. At unit enzyme and SAM, hypothetical labeling and
cleavage have equal hazards. Assume tenfold slower particle loss.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, external, flow, form, function, parameter,
    reads_amount, spend,
)
from runs.contributions import l05_processome as ssu, l07_kmt2a as donor
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


@function(units_of="total")
def vacant(total: Quantity, labeled: Quantity) -> Quantity:
    return total - labeled if total.value > labeled.value else 0 * U


class BoxCDLabel(Component):
    source = "CPX-26377. Count label equivalents within the common processome."
    enzyme: Stock = reads_amount(U)
    sam: Stock = reads_amount(U)
    sah: Stock = reads_amount(U)
    total: Stock = reads_amount(U)
    before: Stock = reads_amount(U)
    after: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    methylate = cycle(
        rate=activity * enzyme * sam * vacant.of(total, before),
        per_cycle=[spend(1, sam), form(1, sah), form(1, before)], publish_extent=True,
    )
    cut = flow(source=before, target=after, rate=ssu.processing.cleavage * before)
    deliver = flow(
        source=after, target=external("labels_entering_pre40s"),
        rate=ssu.processing.remodeling * after, publish_total=True,
    )


active = cell.stock(nucleus, "fbll1_box_cd", U)
before = cell.stock(nucleus, "fbll1_pre_a1_labels", U)
after = cell.stock(nucleus, "fbll1_post_a1_labels", U)
label = BoxCDLabel(
    enzyme=active, sam=donor.sam, sah=donor.sah, total=ssu.pre, before=before, after=after,
)
parts: tuple[Component, ...] = (
    label,
    synthesis(active, 0 * U / T, source="No added FBLL1 particle supply in the reference pulse."),
    degradation(active, 0.1 / T, source="Assume first-order loss of guide-competent particles."),
)
start: dict[Stock, Quantity] = {active: 0 * U, before: 0 * U, after: 0 * U}
