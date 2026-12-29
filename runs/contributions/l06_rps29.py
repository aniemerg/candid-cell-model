"""P62273 assigns one zinc per human uS14. PMID 23636399 supports
40S incorporation. Resolve a precursor with eS7 present and eS27 and
uS14 still missing. Assume uS14 capture first for this subset. Once
incorporated, count one retained zinc per assembly extent in addition
to any zinc subsequently captured with eS27.

At fixed metal input, excess apo uS14 competes with eS27 for zinc
even while uS14 incorporation supplies substrate for eS27. Include
eL37 and ZIP11 when accounting for the shared nuclear metal pool.
"""
from cellmodel import Component, Quantity, Stock, U, T
from runs.contributions import l06_rps27 as small
from runs.contributions.l05_rpl37 import El37Assembly
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class Us14Assembly(El37Assembly):
    source = (
        "Assume reversible nuclear loading. Borrow eL37 mechanism and "
        "eS27 coefficients of 4/(U T) for capture and 0.5/T for release."
    )


apo = cell.stock(nucleus, "apo_rps29", U)
loaded = cell.stock(nucleus, "zinc_rps29", U)
waiting = cell.stock(nucleus, "pre40s_lacking_rps29_rps27", U)
parts: tuple[Component, ...] = (
    Us14Assembly(apo=apo, zinc=small.exchangeable, loaded=loaded, waiting=waiting, ready=small.waiting),
    Access(pool=apo).named("rps29_access"),
    Access(pool=loaded).named("zinc_rps29_access"),
    synthesis(apo, 0 * U / T, source="Optional pre-imported uS14 pulse, matching eL37."),
    degradation(apo, 0.05 / T, source="Borrow apo eS27 loss. Protect bound zinc."),
)
start: dict[Stock, Quantity] = {apo: 0 * U, loaded: 0 * U, waiting: 0 * U}
