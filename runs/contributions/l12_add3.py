"""Q9UEY8, R-HSA-5226999. PMID 20810786 reports alpha and gamma
adducin at adherens junctions in human epithelial monolayers with
effects on cortical actin and spectrin. Model the epithelial pair,
using loose alpha chains outside preassembled alpha-beta tetramers.
Assume two heterodimers per cap by analogy to CPX-2638.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_adducin import junction
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AdducinPair(TransContact):
    source = "Assume one ADD1 per ADD3 with 1 T capture at 1 U and 2 T mean residence."


class EpithelialCap(Component):
    source = (
        "Assume stable tetramers formed by unordered pair encounters "
        "at 1/(U T). Borrow alpha-beta junction capture at 1/(U T) "
        "and release at 0.15/T. Protect one junction until release."
    )
    pair: Stock = reads_amount(U)
    tetramer: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    assembly = parameter(1 / (U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.15 / T, nonnegative=True)
    join = cycle(rate=assembly * pair * pair / 2,
                 per_cycle=[spend(2, pair), form(1, tetramer)])
    cap = cycle(rate=capture * tetramer * site,
                per_cycle=[move(1, tetramer, protected), spend(1, site)], publish_extent=True)
    uncap = cycle(rate=release * protected,
                  per_cycle=[move(1, protected, tetramer), form(1, site)])


alpha, gamma, pair, tetramer, capped = states = tuple(cell.stock(cytosol, name, U) for name in (
    "epithelial_add1", "epithelial_add3", "add1_add3_pair", "add1_add3_tetramer", "add1_add3_spectrin_actb",
))
parts: tuple[Component, ...] = (
    AdducinPair(receptor=alpha, sites=gamma, occupied=pair),
    Access(pool=pair).named("epithelial_adducin_pair_access"),
    EpithelialCap(pair=pair, tetramer=tetramer, site=junction, protected=capped),
)
# Compare filament release across ADD3 doses at matched ADD1. Count
# one ACTB and spectrin per cap, two of each adducin per tetramer or cap.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
