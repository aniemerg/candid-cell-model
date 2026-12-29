"""Reactome R-HSA-9969863, differentiating airway epithelium.

PMC5819421 reports an early HEATR2 (DNAAF5), long SPAG1 and DNAAF2
complex in cytoplasmic dynein preassembly foci. PMC8995097 supports
the alternative PIH1D2-containing platform. Model their overlap only
during the transition when both PIH proteins are supplied. Compare
WDR92 occupancy across HEATR2 inputs with the same free SPAG1.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l12_dnaaf10 import adaptor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EarlyFocus(Component):
    source = (
        "Assume one available long SPAG1 partitions between focus and "
        "RUVBL adaptor states. Association order and stoichiometries "
        "unresolved. Lump focus capture with both partners. Borrow the "
        "1/T capture at unit partners and 2 T release timescale of "
        "l12_dnaaf10. Release PIH1D2 only once clear of RUVBL."
    )
    scaffold: Stock = reads_amount(U)
    heatr2: Stock = reads_amount(U)
    dnaaf2: Stock = reads_amount(U)
    focus: Stock = reads_amount(U)
    pih1d2: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(scaffold, capacity=ceiling * scaffold, grant=proportional)
    partition = share(pair, capacity=ceiling * pair, grant=proportional)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    gather = cycle(rate=capture * scaffold * heatr2 * dnaaf2,
                   per_cycle=[move(1, scaffold, focus), spend(1, heatr2), spend(1, dnaaf2)],
                   publish_extent=True)
    disperse = cycle(rate=release * focus,
                     per_cycle=[move(1, focus, scaffold), form(1, heatr2), form(1, dnaaf2)])
    bind = cycle(rate=association * pih1d2 * scaffold,
                 per_cycle=[move(1, scaffold, pair), spend(1, pih1d2)])
    dissociate = cycle(rate=release * pair,
                       per_cycle=[move(1, pair, scaffold), form(1, pih1d2)])


spag1, dnaaf5, dnaaf2, focus, pih1d2 = (
    cell.stock(cytosol, name, U) for name in (
        "free_full_length_spag1", "free_dnaaf5", "free_dnaaf2",
        "dnaaf5_spag1_dnaaf2", "free_pih1d2",
    )
)
route = EarlyFocus(scaffold=spag1, heatr2=dnaaf5, dnaaf2=dnaaf2, focus=focus, pih1d2=pih1d2, pair=adaptor)
parts: tuple[Component, ...] = (route,)
# Include focus, adaptor and both RUVBL states in total SPAG1.
start: dict[Stock, Quantity] = {s: 0 * U for s in (spag1, dnaaf5, dnaaf2, focus, pih1d2)}
