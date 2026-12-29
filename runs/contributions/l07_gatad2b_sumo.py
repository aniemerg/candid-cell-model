"""R-HSA-9940458. GATAD2B K33 modification changes RbAp46 association.

PMID 16738318, human p66β coimmunoprecipitation. Use the primary
paper's RbAp46 (RBBP7), distinct from RbAp48 (RBBP4) in the current
new-core route. Interpret the K33 substitution result as a provisional
SUMO-dependent association bias. Coassociation can be indirect. Model
a single effective RBBP7 contact before incorporation, without assigning
a substitution within an assembled RBBP4 core.

Hold total GATAD2B and RBBP7 fixed. Compare equal and enhanced capture.
A retained RBBP7 is unavailable for H3 binding. A tagged free GATAD2B
can still enter a new RBBP4 bridge with unchanged kinetics. Count one
SUMO1 in tagged free, contact and bridged forms until the end of a
short pulse. Every transfer releases one UBC9.
"""
from cellmodel import Component, Quantity, Stock, U, cycle, form, parameter, spend
from runs.acetylation import Deacetylation
from runs.contributions import l07_nurd_bridge as b
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_gatad2a_sumo import GatadTransfer, charged, free
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_rbbp7 import reader
from runs.nuclear_inventory import acetylated, cell, nucleus, unmarked


class BetaTransfer(GatadTransfer):
    source = "R-HSA-9940458. Assume K33 transfer by SUMO1-loaded UBC9 at 1/(U T)."


class Rbap46Capture(BAF45Binding):
    source = "Assume one 1/(U T) encounter and 2 T residence, matching RBBP7 tail exchange."


class TaggedCapture(Rbap46Capture):
    source = "Borrow 1.5-fold illustrative SUMO association gain from GATAD2A."
    gain = parameter(1.5, nonnegative=True)
    bind = cycle(
        rate=gain * BAF45Binding.association * BAF45Binding.scaffold * BAF45Binding.partner,
        per_cycle=[spend(1, BAF45Binding.scaffold), spend(1, BAF45Binding.partner),
                   form(1, BAF45Binding.assembled)], publish_extent=True,
    )


tagged, contact, retained = (cell.stock(nucleus, name, U) for name in (
    "gatad2b_k33_sumo1", "gatad2b_rbbp7", "sumo1_gatad2b_rbbp7",
))
start: dict[Stock, Quantity] = {tagged: 0 * U, contact: 0 * U, retained: 0 * U}
parts: tuple[Component, ...] = (
    BetaTransfer(loaded=charged, spent=free, reader=b.gatad2b, modified=tagged),
    Rbap46Capture(scaffold=b.gatad2b, partner=reader, assembled=contact),
    TaggedCapture(scaffold=tagged, partner=reader, assembled=retained),
    RemodelerAccess(pool=tagged).named("sumo_gatad2b_access"),
)
for key, mbd in (("sumo_gatad2b_mbd2", b.mbd2), ("sumo_gatad2b_mbd3", b.mbd3)):
    bridge = cell.stock(nucleus, key, U)
    start[bridge] = 0 * U
    parts += (
        b.NuRDBridge(available=b.core, mbd=mbd, gatad=tagged, bound=bridge).named(key + "_assembly"),
        Deacetylation(catalyst=bridge, substrate=acetylated, recovered=unmarked).named(key + "_erase"),
    )
