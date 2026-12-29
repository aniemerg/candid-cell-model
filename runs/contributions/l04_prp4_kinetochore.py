"""PMID 17998396, human mitotic cells. PRP4K supports kinetochore
localization of MPS1 and MAD1/2. Model recruitment rather than a
direct phosphorylation. Use a supplemental mobile TTK pulse in
place of equal prelocalized l10_ttk.active. Assume rapid access of
nuclear PRP4K after envelope breakdown. Limit this route to the
mitotic pulse with open recruitment sites supplied as unloaded
kinetochore equivalents, excluding preoccupied sites. Localized
TTK stays at its site until existing active loss. PRP4K returns
to its available pool, with no additional enzyme production.

Count occupied sites with free and spliceosome-associated PRP4K.
Vary PRP4K at fixed mobile TTK for BUB1 Thr461 marking and MAD1
docking. Each placement moves one kinase from mobile to localized.
Site retirement is implicit with active TTK loss.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_u46 as splice, l10_ttk as mitosis
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MpsPlacement(Component):
    source = "Assume 1 T transfer at unit mobile TTK, matching BUB1-dependent MAD1 capture."
    mobile: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    localized: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    place = cycle(rate=capture * occupied * mobile,
                  per_cycle=[move(1, mobile, localized), spend(1, occupied), form(1, released)],
                  publish_extent=True)


mobile, sites, occupied = states = tuple(
    cell.stock(cytosol, name, U) for name in ("mobile_mitotic_ttk", "unloaded_ttk_sites", "kinetochore_prp4k")
)
parts: tuple[Component, ...] = (
    Access(pool=occupied).named("kinetochore_prp4k_access"),
    # Borrow MAD1 recruitment 1/(U T) contact and 2 T residence.
    CapPartner(cap=sites, partner=splice.kinase, occupied=occupied,
               association=1 / (U * T)).named("mitotic_prp4k_docking"),
    MpsPlacement(mobile=mobile, occupied=occupied, localized=mitosis.active, released=splice.kinase),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
