"""Q99543. How much ZRF1 can occupy H2AK119ub after mRAC assembly?

PMC3067906 motivates one MPP11/DNAJC2 and one Hsp70L1/HSPA14 per
cytosolic mRAC. PMID 21179169 human cells support nuclear recognition
of H2AK119ub and PRC1 displacement. Test partition of a finite cohort
between these roles. Restrict nuclear exchange to unassembled ZRF1.
No client specificity or HSPA14 ATP hydrolysis assigned to assembly.

Treat a ZRF1-covered mark as unavailable to PRC1-driven compaction
and erasure until release. A masking hypothesis, without assigning
a deubiquitinase activity or changing promoter specificity. Total
15300 hepatocyte copies (PMID 35579278) cannot determine partition.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l02_bgn import ProteoglycanRetention
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, h2aub, nucleus


class ZRF1Contact(ProteoglycanRetention):
    source = "Assume 1/(U T) capture, 4 T residence for either partner in a closed short pulse."


class ZRF1Partition(Component):
    source = "Use equal illustrative 2 T exchange waits with buffered transport partners."
    mobile: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    entry = parameter(0.5 / T, nonnegative=True)
    exit_rate = parameter(0.5 / T, nonnegative=True)
    enter = flow(source=mobile, target=available, rate=entry * mobile)
    leave = flow(source=available, target=mobile, rate=exit_rate * available)


mobile = cell.stock(cytosol, "free_dnajc2", U)
hspa14 = cell.stock(cytosol, "free_hspa14", U)
mrac = cell.stock(cytosol, "dnajc2_hspa14", U)
available = cell.stock(nucleus, "free_zrf1", U)
covered = cell.stock(nucleus, "zrf1_h2ak119ub", U)
parts: tuple[Component, ...] = (
    ZRF1Partition(mobile=mobile, available=available),
    Access(pool=mobile).named("dnajc2_access"),
    Access(pool=available).named("nuclear_zrf1_access"),
    Access(pool=h2aub).named("zrf1_h2aub_access"),
    ZRF1Contact(core=mobile, partner=hspa14, bound=mrac).named("mrac_assembly"),
    ZRF1Contact(core=available, partner=h2aub, bound=covered).named("zrf1_chromatin"),
)
# Compare compaction extent at fixed DNAJC2 across HSPA14 inputs.
# H2A totals include covered once. ZRF1 totals include both complexes.
start: dict[Stock, Quantity] = {s: 0 * U for s in (mobile, hspa14, mrac, available, covered)}
