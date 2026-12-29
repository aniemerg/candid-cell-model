"""Q9Y4L1 HYOU1 (ORP150, GRP170). Which secretory cargo still leaves
the ER when luminal ATP is scarce?

PMID 10837345 (canine MDCK cells): hypoxia raises ORP150 and its
binding to GP80/clusterin. With ORP150 antisense, GP80 stays in the
ER and its maturation is delayed in hypoxia. ORP150 binds
ATP-agarose and releases GP80 at a lower ATP concentration. Borrow
this across species for human clusterin, P10909. No concentration
from that assay is mapped to U.

Cargo enters as immature ER clusterin, a conditional input at zero.
It becomes export ready either unaided, with a 1 U ATP half-point
that lumps BiP-type cycles, or after a HYOU1 hold that releases at
a tenfold lower half-point. Each maturation turns one shared ER ATP
into ADP. Ready cargo takes shared COPII capacity to the Golgi.
With ER ATP low, export then depends on free HYOU1. Vary ER ATP
import at fixed clusterin and compare Golgi arrival with and
without HYOU1, and coat left for other cargo.

Count clusterin across immature, held, ready, coated, outbound and
Golgi forms. The BiP exchange activity of GRP170 is not modeled
here. SIL1 stays the only explicit exchange factor.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_ficd import adp_er, atp_er
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import Budding, free as coat
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LowAtpRelease(Component):
    source = (
        "Assumed rates. Unit encounter and 5 T unproductive escape "
        "as for DNAJC3. Release and unaided maturation both 1/T at "
        "saturating ATP, so only the half-points differ: 0.1 U with "
        "HYOU1, 1 U without. The tenfold ratio stands for 'lower ATP' "
        "in PMID 10837345 and is replaceable. One ATP to ADP per "
        "maturation, phosphate buffered. HYOU1 is retained."
    )
    chaperone: Stock = reads_amount(U)
    immature: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.2 / T, nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    half = parameter(0.1 * U, within=(0.001, 1000))
    unaided = parameter(1 / T, nonnegative=True)
    unaided_half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(rate=capture * chaperone * immature,
                 per_cycle=[move(1, immature, held), spend(1, chaperone)])
    escape = cycle(rate=off * held,
                   per_cycle=[move(1, held, immature), form(1, chaperone)])
    finish = cycle(rate=release * held * atp / (half + atp),
                   per_cycle=[move(1, held, ready), form(1, chaperone), move(1, atp, adp)],
                   publish_extent=True)
    mature = cycle(rate=unaided * immature * atp / (unaided_half + atp),
                   per_cycle=[move(1, immature, ready), move(1, atp, adp)],
                   publish_extent=True)


available, immature, held, ready, loaded, outbound, golgi = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "er_available_hyou1", "er_immature_clusterin", "er_hyou1_clusterin",
        "er_export_ready_clusterin", "copii_clusterin", "outbound_clusterin",
        "golgi_clusterin",
    ))
# Mathieson PMID 29449567 Data 2 row 2113, non-dividing primary human
# hepatocytes, total HYOU1 173.539 and 158.206 h. Gene-level match.
# Apply the mean to free protein only on the 10 min/T sensitivity
# mapping l02_dnajc3 borrows. A proxy, not a measured free lifetime.
loss = 0.693147 / (165.873 * 6)
parts: tuple[Component, ...] = (
    Access(pool=available).named("l02_hyou1_free_access"),
    Access(pool=immature).named("l02_immature_clusterin_access"),
    Access(pool=held).named("l02_hyou1_clusterin_access"),
    LowAtpRelease(chaperone=available, immature=immature, held=held, ready=ready,
                  atp=atp_er, adp=adp_er).named("l02_hyou1_clusterin"),
    Budding(cargo=ready, capacity=coat, loaded=loaded, outbound=outbound,
            arrived=golgi).named("l02_clusterin_export"),
    synthesis(immature, 0 * U / T, source="Conditional clusterin translocation into the ER."),
    synthesis(available, loss * U / T, source="Assume balanced ER input at unit free stock."),
    degradation(available, loss / T, source="Hepatocyte proxy as above."),
)
start: dict[Stock, Quantity] = {available: 1 * U, **{s: 0 * U for s in states[1:]}}
