"""PMID 12217962 reports human testis expression, direct TBP
binding and complementation of hamster TAF1 deficiency. Model
a conditional male germ-cell pulse with little incoming TAF1.
Assume TAF1L can accept the same TAF11:13:TBP module and other
partners. Order represents cytosolic allotment before effective
import via TAF2 and TAF7. Treat resulting TFIID as functionally
interchangeable in that cohort. No distinct histone mark inferred.

Compare equal TAF11 and TAF13 with and without a TAF1L template
for TBP allocation, TAF7 release and TFIID-dependent transcription.
One TAF1L and TBP per paired and downstream unit. Supply the rest
without either partner or TAF2 and TAF7, excluding canonical TAF1.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l04_taf11_13 as assembly
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


chain, supply, initial = assembly.taf_supply("taf1l")
paired = cell.stock(cytosol, "taf1l_taf11_13_tbp", U)
rest = cell.stock(cytosol, "tfiid_germline_sets_without_taf1_2_7_11_13_tbp", U)
parts: tuple[Component, ...] = (
    *supply,
    # Assume 1 T unit capture and 2 T residence as for TBP incorporation.
    assembly.CapPartner(cap=chain, partner=assembly.ternary, occupied=paired,
                        association=1 / (U * T)).named("taf1l_tbp_binding"),
    assembly.Access(pool=paired).named("taf1l_tbp_access"),
    assembly.TbpPlacement(module=paired, partners=rest,
                          product=assembly.later.partial).named("taf1l_tbp_placement"),
)
start: dict[Stock, Quantity] = {paired: 0 * U, rest: 0 * U, **initial}
