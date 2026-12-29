"""Assemble the complementary TFIID set for TAF2-8-10 delivery.

Q6P1X5 doi:10.1038/ncomms7011 supports a cytosolic TAF2-8-10
module with TAF8-dependent import. Retain that single delivery in
l04_taf8_10. PMID 23292512 and doi:10.1038/s41594-023-01026-3
motivate two core halves and TAF1 as central scaffold. Resolve the
other subunits from shared pools. Assume commitment of TAF3-10
to completed TAF1 before two core halves, TAF11-13-TBP and TAF7.
Treat arrival of this matched set as effective rapid nuclear entry,
without inferring import of the entire complex in one step.

Instead of preloading the l04_taf8_10 remaining set, vary TAF2
templates at fixed TAF8, TAF10 and TAF1. Follow competition for
the TAF8 pair, TAF7 release and TFIID allocation to CCND1 and INHA.
The complementary set contributes one TAF10 and no TAF2 or TAF8.
The arriving trimer contributes all three and no additional TBP.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l04_taf27 as late, l04_taf8_10 as module
from runs.contributions.l04_taf3 import pair
from runs.contributions.l04_taf11_13 import ternary, TbpPlacement
from runs.contributions.l04_taf12 import CoreScaffold
from runs.contributions.l07_taf4_core import pentamer
from runs.contributions.l07_taf10 import chain
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TafTwoPlacement(TbpPlacement):
    source = "Assume 1/(U T) commitment at the shared TBP placement scale. Transport factors implicit."


first, core, basal = states = tuple(cell.stock(cytosol, key, U) for key in (
    "taf1_3_10", "taf1_3_10_two_core_halves", "tfiid_without_taf2_7_8_10_module",
))
parts: tuple[Component, ...] = (
    TafTwoPlacement(module=pair, partners=chain, product=first).named("taf1_add_taf3_10"),
    CoreScaffold(paired=pentamer, remaining=first, scaffold=core).named("taf2_acceptor_core"),
    TafTwoPlacement(module=ternary, partners=core, product=basal).named("taf2_acceptor_tbp"),
    TafTwoPlacement(module=late.targets["taf7"][3], partners=basal,
                    product=module.remaining).named("taf2_acceptor_taf7"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
