"""R-HSA-1602473. Compare equal chain inputs of initially clipped
and fully active MMP1 for type I collagen use and LOX access. Include
all four newly occupied states in both enzyme and collagen totals.
Share long and short chain bundles with the fully activated route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions import l02_mmp1 as full
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class AutoProcessing(Component):
    source = (
        "PMID 2176865, initial serine protease cleavage precedes "
        "intramolecular activation. Assume an exposed intermediate "
        "and effective 1 T cleavage as for MMP1 chain processing. "
        "Water and zinc buffered. No direct conversion to 41 kDa."
    )
    precursor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    piece: Stock = reads_amount(U)
    rate = parameter(1 / T, nonnegative=True)
    cut = cycle(rate=rate * precursor, per_cycle=[move(1, precursor, product), form(1, piece)],
                publish_extent=True)


class PartialCollagenase(full.InterstitialCollagenase):
    source = (
        "PMID 2176865, about 20 percent relative activity for 42 kDa "
        "MMP1. Scale the entire type I turnover clock by 0.2, retaining "
        "relative capture, dissociation, unwinding and chain cleavage "
        "rates. Individual microscopic rates are unknown."
    )


intermediate, partial, piece, bound, opened, once, twice = states = tuple(
    cell.stock(cytosol, "mmp1_" + name, U) for name in (
        "initially_clipped", "42kda", "auto_fragment", "42kda_bound", "42kda_open",
        "42kda_once", "42kda_twice",
    )
)
parts: tuple[Component, ...] = (
    AutoProcessing(precursor=intermediate, product=partial, piece=piece).named("mmp1_autoprocessing"),
    PartialCollagenase(enzyme=partial, substrate=full.collagen, bound=bound, open_helix=opened,
                        once=once, twice=twice, long=full.long, short=full.short,
                        capture=0.2 / (U * T), off=0.1 / T, unwind=0.1 / T, cut=0.2 / T),
    Access(pool=partial).named("partial_mmp1_access"),
    degradation(partial, 0.05 / T, source="Borrow mature MMP1 lifetime for free 42 kDa material."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
