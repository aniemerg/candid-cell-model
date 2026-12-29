"""P05386, human P1/P2 N-terminal domain structure PMID 22135285.

Reallocate a subset of q.ready to P0-bearing particles with empty
lateral stalks. Count one P1 and one P2 per heterodimer, two dimers
per completed stalk. Select full occupancy for the cohort passed to
ordinary eEF2 and modified eEF2. This defines a fully assembled subset,
without claiming partial stalks have zero activity. Final associations
persist through factor recruitment and ribosome recycling.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l06_queuine as q
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class StalkAssembly(Component):
    source = (
        "Assume equivalent positions and lump both possible single-site "
        "states. Borrow eEF2 4/(U T) capture scale and assume 2 T mean "
        "free dimer lifetime against dissociation."
    )
    p1: Stock = reads_amount(U)
    p2: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    capture = parameter(4 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    dimerize = cycle(rate=capture * p1 * p2,
                     per_cycle=[spend(1, p1), spend(1, p2), form(1, pair)])
    dissociate = cycle(rate=off * pair, per_cycle=[spend(1, pair), form(1, p1), form(1, p2)])
    first = cycle(rate=2 * capture * empty * pair,
                  per_cycle=[move(1, empty, single), spend(1, pair)])
    second = cycle(rate=capture * single * pair,
                   per_cycle=[move(1, single, ready), spend(1, pair)], publish_extent=True)


p1, p2, pair, empty, single = (cell.stock(cytosol, key, U) for key in (
    "free_rplp1", "free_rplp2", "rplp1_rplp2", "q_80s_p0_only", "q_80s_p0_one_dimer",
))
parts: tuple[Component, ...] = (
    StalkAssembly(p1=p1, p2=p2, pair=pair, empty=empty, single=single, ready=q.ready),
    Access(pool=pair).named("stalk_dimer_access"),
    *(part for chain in (p1, p2) for part in (
        Access(pool=chain).named(chain.key.replace(".", "_") + "_stalk_access"),
        synthesis(chain, 0 * U / T, source="Optional free acidic protein supply."),
        degradation(chain, 0.05 / T, source="Borrow eEF2 free loss. Dimers protected."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (p1, p2, pair, empty, single)}
