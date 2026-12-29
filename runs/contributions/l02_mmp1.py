"""R-HSA-1454822. Compete for intact type I collagen before oxidation.

PMID 15257288 supports local unwinding and successive cuts of the
three chains by MMP1. Model an accessible uncrosslinked cohort and
keep the enzyme engaged until all three cuts. No fixed chain order.
Resolve long and short products as separate bundles of chain pieces,
not two collagen molecules. Use free intact matrix for DDR1 access.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l01_pcolce2 import collagen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CollagenaseBudget(Component):
    source = "Allow two simultaneous unit matrix encounters plus free enzyme loss."
    available: Stock = reads_amount(U)
    limit = parameter(3 / T, nonnegative=True)
    access = share(available, capacity=limit * available, grant=proportional)


class InterstitialCollagenase(Component):
    source = (
        "Borrow 1 T unit capture from LOX. Assume 2 T unwinding "
        "and 2 T dissociation times before commitment, then 1 T "
        "per chain cut. No dissociation of partially cut complexes. "
        "Water and catalytic metals buffered."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    open_helix: Stock = reads_amount(U)
    once: Stock = reads_amount(U)
    twice: Stock = reads_amount(U)
    long: Stock = reads_amount(U)
    short: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    unwind = parameter(0.5 / T, nonnegative=True)
    cut = parameter(1 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(bound, capacity=limit * bound, grant=proportional)
    bind = cycle(rate=capture * enzyme * substrate,
                 per_cycle=[move(1, substrate, bound), spend(1, enzyme)])
    release = cycle(rate=off * bound, per_cycle=[move(1, bound, substrate), form(1, enzyme)])
    expose = flow(source=bound, target=open_helix, rate=unwind * bound)
    first = flow(source=open_helix, target=once, rate=cut * open_helix)
    second = flow(source=once, target=twice, rate=cut * once)
    last = cycle(rate=cut * twice,
                 per_cycle=[move(1, twice, long), form(1, short), form(1, enzyme)], publish_extent=True)


active = cell.stock(cytosol, "extracellular_active_mmp1", U)
bound, opened, once, twice, long, short = states = tuple(
    cell.stock(cytosol, "matrix_mmp1_i_" + label, U)
    for label in ("bound", "unwound", "one_cut", "two_cuts", "long", "short")
)
route = InterstitialCollagenase(enzyme=active, substrate=collagen, bound=bound, open_helix=opened,
                               once=once, twice=twice, long=long, short=short)
parts: tuple[Component, ...] = (
    CollagenaseBudget(available=active), route,
    synthesis(active, 0 * U / T, source="Conditional processed enzyme pulse only."),
    degradation(active, 0.05 / T, source="Borrow extracellular BMP1 free lifetime."),
)
# At matched intact collagen vary active MMP1 and compare LOX extent
# and DDR1 phosphorylation. Include four occupied forms in enzyme
# and collagen totals. Add 0.75 long + 0.25 short to collagen equivalents.
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, *states)}
