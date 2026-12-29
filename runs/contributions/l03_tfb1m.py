"""Q8WVM0 RHEA:78527. Human TFB1M and helix 45, PMID 31251801.
Follow both adjacent 12S adenosines through N6 dimethylation.
Index by methyl count without imposing a site order. Route this
optional cohort through NSUN4 afterward by hypothesis. Existing
C841-unmarked input is assumed already complete at helix 45.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l03_mettl8 import sam, sah
from runs.contributions.l03_nsun4 import unmarked
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HelixTransfer(Component):
    source = (
        "Pool enzyme access across all four substrate classes with "
        "equal apparent affinities, 1 U midpoint and 1/T turnover "
        "per methyl as in NSUN4. Assume distributive steps and "
        "buffer protons. Retain incomplete RNA when SAM runs short."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    current: Stock = reads_amount(U)
    other1: Stock = reads_amount(U)
    other2: Stock = reads_amount(U)
    other3: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    transfer = cycle(
        rate=turnover * enzyme * donor / (1 * U + donor)
             * current / (1 * U + current + other1 + other2 + other3),
        per_cycle=[move(1, current, product), move(1, donor, spent)], publish_extent=True,
    )


active = cell.stock(matrix, "active_tfb1m", U)
particles = tuple(cell.stock(matrix, f"pre_ssu_h45_methyl_count_{i}", U) for i in range(4))
steps = tuple(
    HelixTransfer(enzyme=active, donor=sam, spent=sah, current=particles[i],
                  other1=particles[(i+1)%4], other2=particles[(i+2)%4], other3=particles[(i+3)%4],
                  product=target).named(f"tfb1m_transfer_{i+1}")
    for i, target in enumerate((*particles[1:], unmarked))
)
# Q9H5Q4 RHEA:58728. PMID 17031457 reports weaker human TFB2M
# rRNA methyltransferase activity. Test a single transfer on unmarked
# helix 45 as a conditional substrate assignment only. No assumed
# in vivo rescue. Count only enzyme available outside POLRMT initiation.
# Compare equal donor and TFB1M with and without one U of that pool.
# A 10-fold slower illustrative rate encodes the reported rank only.
minor = cell.stock(matrix, "tfb2m_available_for_12s", U)


class MinorTransfer(HelixTransfer):
    source = "Borrow TFB1M competition with one tenth the turnover, PMID 17031457."
    minor_rate = parameter(0.1 / T, nonnegative=True)
    transfer = cycle(
        rate=minor_rate * HelixTransfer.enzyme * HelixTransfer.donor / (1 * U + HelixTransfer.donor)
             * HelixTransfer.current / (1 * U + HelixTransfer.current + HelixTransfer.other1
                                        + HelixTransfer.other2 + HelixTransfer.other3),
        per_cycle=[move(1, HelixTransfer.current, HelixTransfer.product),
                   move(1, HelixTransfer.donor, HelixTransfer.spent)], publish_extent=True,
    )


alternate = MinorTransfer(
    enzyme=minor, donor=sam, spent=sah, current=particles[0],
    other1=particles[1], other2=particles[2], other3=particles[3],
    product=particles[1],
).named("tfb2m_first_transfer")
# PMID 29449567 Data 2 row 4838. Borrow nondividing human hepatocyte
# protein half-life (mean 24.686 and 25.16 h) for active fraction,
# with local 10 min/T time scale.
loss = 0.693147 / (24.923 * 6 * T)
parts: tuple[Component, ...] = (
    *steps, alternate,
    Access(pool=particles[0]).named("helix45_first_transfer_access"),
    degradation(minor, 0.05 / T, source="Assume NSUN4-like 20 T lifetime."),
    synthesis(active, loss * (1 * U), source="Balance unit active TFB1M delivery."),
    degradation(active, loss, source="Hepatocyte half-life proxy above."),
)
# Pulse class zero. Compare NSUN4 input at fixed SAM with less TFB1M.
# SAH formed here equals retained methyls plus four per completed RNA.
start: dict[Stock, Quantity] = {active: 1 * U, minor: 0 * U, **{p: 0 * U for p in particles}}
