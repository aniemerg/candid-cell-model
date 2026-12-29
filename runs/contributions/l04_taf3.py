"""PMC10104070. Human TFIID has distinct histone-fold pairs
TAF3:TAF10 and TAF11:TAF13. Test their joint supply through the
TAF4:TAF12 scaffold branch. Use cytosolic allotments as in l04_taf12,
without requiring a direct TAF3:TAF13 interaction. Resolve one TAF10
here, keeping the other with TAF8 in the supplemental partner set.
Use this input instead of the equivalent l04_taf12.remaining pulse.

Vary TAF3 RNA at equal TAF13 and TAF10 templates. Follow ribosomes,
TAF8 pairing and consumption of the TAF11:TAF13:TBP module. Keep
one TAF3 per paired or committed set until holoenzyme retirement.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l04_taf8_10 as shared, l04_taf12 as scaffold
from runs.contributions.l04_taf11_13 import Access, CapPartner, TbpPlacement, taf_supply
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


three, supply, initial = taf_supply("taf3")
pair = cell.stock(cytosol, "taf3_taf10", U)
partners = cell.stock(cytosol, "taf12_partner_sets_without_taf3_taf10", U)
parts: tuple[Component, ...] = (
    *supply,
    Access(pool=pair).named("taf3_taf10_access"),
    # Match TAF8 capture and 2 T residence. Assume 1 T unit placement as for TBP.
    CapPartner(cap=three, partner=shared.ten, occupied=pair, association=1 / (U * T)).named("taf3_taf10_pair"),
    TbpPlacement(module=pair, partners=partners, product=scaffold.remaining).named("taf3_taf10_placement"),
)
start: dict[Stock, Quantity] = {pair: 0 * U, partners: 0 * U, **initial}
