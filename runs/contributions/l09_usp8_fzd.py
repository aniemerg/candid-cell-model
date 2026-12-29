"""R-HSA-4641236. PMID 20495530 supports Frizzled rescue by
USP8. Select occupied LRP6 complexes and leave FZD paralogue open.
Represent one modification unit per RNF43 event. Retain detached
Ub separately because the upstream donor is a generic package.
Compare DVL3 recruitment, receptor sorting and ENaC clearance as
USP8 varies. Held substrate counts toward USP8, WNT3A, LRP6, FZD
and modification balances. Water buffered.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_rnf43 import marked, engaged
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_commd10 import enzyme
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FrizzledContact(InhibitorBinding):
    source = (
        "Assume fast exchange of the accessible USP8 pool between "
        "endosome and surface in the cytosolic index. Borrow 1/(U T) "
        "capture and 0.5/T release before irreversible uptake."
    )


class FrizzledClearance(Component):
    source = (
        "Use USP15-like 1/T cleavage and immediate release. "
        "Restore ligand-bound receptor with LRP6 retained."
    )
    held: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    restored: Stock = reads_amount(U)
    detached: Stock = reads_amount(U)
    hydrolysis = parameter(1 / T, nonnegative=True)
    rescue = cycle(rate=hydrolysis * held,
                   per_cycle=[move(1, held, restored), form(1, enzyme), form(1, detached)],
                   publish_extent=True)


held = cell.stock(cytosol, "usp8_wnt3a_ub_fzd_lrp6", U)
detached = cell.stock(cytosol, "fzd_detached_ubiquitin_packages", U)
parts: tuple[Component, ...] = (
    FrizzledContact(inhibitor=enzyme, partner=marked, bound=held).named("usp8_fzd_frizzledcontact"),
    FrizzledClearance(held=held, enzyme=enzyme, restored=engaged, detached=detached),
    Access(pool=enzyme).named("usp8_free_access"),
    Access(pool=marked).named("ub_fzd_lrp6_access"),
    Access(pool=held).named("usp8_fzd_lrp6_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U, detached: 0 * U}
