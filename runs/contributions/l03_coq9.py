"""O75208 PMID 30661980 and PMC10058641. Human COQ9 binds
isoprenoids and associates with COQ7. Test presentation of membrane
DMQ10 by newly supplied COQ9 before entry into the shared late pool.
This order is illustrative. No autonomous COQ9 hydroxylation.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_coq7 import dmq, bound, nadh, nad, oxygen
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class CoqPresentation(Component):
    source = (
        "One accessible ring per COQ9 and one COQ7 site per "
        "COQ9, irrespective of oligomer state. Assume a 1 T "
        "encounter at unit stocks and 2 T residence. Borrow "
        "l03_coq7 oxygenation stoichiometry and unit slope."
    )
    free: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    oxidation = parameter(1 / (U * U * U * T), nonnegative=True)
    capture = cycle(rate=binding * free * lipid,
                    per_cycle=[move(1, free, loaded), spend(1, lipid)])
    detach = cycle(rate=release * loaded,
                   per_cycle=[move(1, loaded, free), form(1, lipid)])
    insert = cycle(rate=oxidation * partners * loaded * donor * oxygen,
                   per_cycle=[move(1, loaded, product), spend(1, partners),
                              move(1, donor, spent), spend(1, oxygen)], publish_extent=True)


free, loaded, partners = (
    cell.stock(matrix, name, U)
    for name in ("free_coq9", "coq9_dmq10", "late_coq_capacity_lacking_coq9")
)
# Complement includes active diiron COQ7 and the other late
# components including COQ3 and COQ5. Mean free loss proxy from
# human hepatocyte total half-lives, PMID 29449567 Data 2 row
# 991, hours at a local assumed 10 min/T.
loss = 0.693147 / (((111.187 + 116.442) / 2) * 6 * T)
parts: tuple[Component, ...] = (
    CoqPresentation(free=free, lipid=dmq, loaded=loaded, partners=partners,
                    donor=nadh, spent=nad, oxygen=oxygen, product=bound),
    Access(pool=dmq).named("dmq10_access"),
    Access(pool=loaded).named("coq9_presentation_access"),
    Access(pool=free).named("coq9_free_access"),
    degradation(free, loss, source="Pulse of imported COQ9 before complex entry."),
)
# Compare limiting partners at fixed DMQ10 and free COQ9. Loaded
# retains one ring away from existing COQ7. Successful presentation
# adds one occupied late unit that COQ3 can release for reuse.
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, loaded, partners)}
