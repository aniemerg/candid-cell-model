"""Q8WXD5 and PMID 17023415. Gemin8 connects Gemin6/7 to SMN
and supports Sm association. Resolve one dimer per optional Gemin8-
bearing precursor slot without assigning whole oligomer stoichiometry.
STRAP continues to govern cytosolic retention. Gemins 3 to 5 remain
exchangeable clients of the compact U2 route.

Compare 0 and 0.25 U Gemin6 at matched precursor and Gemin7 for
Sm capture and U1 versus U2 delivery. Count one pair and one precursor
per additional slot. Include shuttled, loaded and free SMN together
with existing whole-complex production and loss.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l01_smn as assembly
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GeminIncorporation(Component):
    source = "Assume 1 T encounter per step at 0.25 U partner and 2 T dimer residence."
    pair: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    association = parameter(4 / (U * T), nonnegative=True)
    recruit = cycle(rate=association * pair * precursor,
                    per_cycle=[spend(1, pair), spend(1, precursor), form(1, active)],
                    publish_extent=True)


gemin6, gemin7, pair, precursor = (
    cell.stock(cytosol, name, U) for name in
    ("free_gemin6", "free_gemin7", "gemin6_gemin7", "gemin8_smn_incomplete")
)
parts: tuple[Component, ...] = (
    CapPartner(cap=gemin6, partner=gemin7, occupied=pair,
               association=4 / (U * T)).named("gemin6_gemin7_binding"),
    Access(pool=pair).named("gemin6_gemin7_access"),
    GeminIncorporation(pair=pair, precursor=precursor, active=assembly.smn),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (gemin6, gemin7, pair, precursor)}
