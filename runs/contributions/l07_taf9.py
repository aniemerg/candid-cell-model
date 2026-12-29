"""Q16594. PMC6292499 supports human TAF9 sharing and TAF5L
association with CCT. Extrapolate the TFIID TAF5 checkpoint to
TAF5L and TAF6L as a hypothesis. Choose a TAF9-bearing SAGA
(PMID 11564863), distinct from the TAF9B particle in
doi:10.1038/s41594-021-00682-7. Assume one trimer per scaffold.

At matched TAF9 RNA compare available TAF6L with TAF6 held fixed.
Follow CCT release, TFIID completion and TAF1-dependent CCND1
output. Use the smaller input set instead of l07_taf12.rest.
Each trimer commits one TAF9 to a SAGA precursor awaiting the
TAF12 and TAF10 modules. No fresh KAT2A is introduced. Return
one cage and account for one effective ATP per productive pass.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l07_taf4_core as t
from runs.contributions.l07_supt7l import SptImport
from runs.contributions.l07_taf12 import rest
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class SagaCheckpoint(t.TafCheckpoint):
    source = "Borrow TAF5 3/(U T) cage capture and 1/(U² T) ATP-dependent handoff to TAF6L:9."


class SagaTrimerImport(SptImport):
    source = "Assume 1 T transit for trimer and 1/(U T) commitment with remaining SAGA partners."


five, five_rules, five_start = t.taf_supply("taf5l")
six, six_rules, six_start = t.taf_supply("taf6l")
held, pair, trimer = (
    cell.stock(cytosol, key, U) for key in ("cct_taf5l", "taf6l_taf9", "taf5l_taf6l_taf9")
)
imported = cell.stock(nucleus, "imported_taf5l_taf6l_taf9", U)
remainder = cell.stock(nucleus, "saga_remainder_before_taf5l_trimer", U)
parts: tuple[Component, ...] = (
    *five_rules, *six_rules,
    t.CapPartner(cap=six, partner=t.nine, occupied=pair, association=1 / (U * T)).named("taf6l_9_pair"),
    t.Access(pool=pair).named("taf6l_9_access"),
    SagaCheckpoint(chain=five, cage=t.cct, held=held, pair=pair, trimer=trimer,
                   atp=t.atp_c, adp=t.adp_c, pi=t.phosphate_c),
    SagaTrimerImport(pair=trimer, nuclear=imported, remainder=remainder, complete=rest),
)
start: dict[Stock, Quantity] = {
    **five_start, **six_start, held: 0 * U, pair: 0 * U, trimer: 0 * U, imported: 0 * U, remainder: 0 * U,
}
