"""Plasma methemoglobin and albumin draw from the same free hemopexin.

Count two hemes per intact dimer, four per initially loaded
adult tetramer. Include empty sites in the globin balance and delivered
lysosomal heme in the heme balance. Follow LRP1 availability.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l11_a1m import hpx, loaded
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GlobinTransfer(Component):
    source = (
        "Reactome R-HSA-2168884 PMID 8855948 transfer at 37 C. "
        "doi:10.1074/jbc.272.28.17385 human beta hemin dissociation "
        "1.5/h in tetramers versus 15/h in dimers at 37 C with a "
        "different acceptor. Borrow only tenfold beta acceleration. "
        "Assume slow sites 0.1/T and dimer beta 1/T, fixed association "
        "state, 1 U hemopexin capture midpoint. Lump dissociation and "
        "capture. No implied change of iron oxidation state."
    )
    slow: Stock = reads_amount(U)
    fast: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    release = parameter(0.1 / T, nonnegative=True)
    ratio = parameter(10, nonnegative=True)
    _capture = release * available / (1 * U + available)
    basal = cycle(rate=_capture * slow,
                  per_cycle=[move(1, slow, empty), move(1, available, product)], publish_extent=True)
    # Beta-first limit. The remaining alpha site enters slow exchange.
    rapid = cycle(rate=_capture * ratio * fast,
                  per_cycle=[move(1, fast, empty), form(1, slow), move(1, available, product)], publish_extent=True)


slow, fast, empty = (
    cell.stock(cytosol, name, U) for name in (
        "external_methb_slow_sites", "external_methb_intact_dimers", "external_empty_globin_sites",
    )
)
# Supply four slow sites per tetramer or one fast unit per intact free dimer.
parts: tuple[Component, ...] = (
    GlobinTransfer(slow=slow, fast=fast, empty=empty, available=hpx, product=loaded),
)
start: dict[Stock, Quantity] = {slow: 0 * U, fast: 0 * U, empty: 0 * U}
