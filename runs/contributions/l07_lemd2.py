"""Feed CHMP7 from BANF1-dependent LEM2 recruitment in late anaphase.

Q8NC56 PMIDs 32494070 and 28242692 support chromatin targeting and
subsequent CHMP7 recruitment during nuclear envelope reformation.
Use the ANKLE2-recovered BANF1 dimer as a chromatin tether. Assume
one effective LEM2 set per dimer and one spindle intersection per set,
with membrane and microtubule engagement implicit. Follow the shared
cytosol convention for exposed mitotic membrane. Count tethered
BANF1 through sealing over this short pulse. No new ESCRT steps.

Replace equivalent preloaded LEM2 openings with bare intersections.
Vary free LEM2 at matched phospho-BANF1 and PP2A. Compare emerin
bridges, endosomal ESCRT-III availability and sealed sites. Include
the tether and all five l09_chmp7 opening states in both LEM2 and
BANF1 totals. Non-dividing hepatocyte lifetimes (PMID 29449567)
cannot set mitotic turnover or T. Use stable closed cohorts.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_smarcc import CoreCommitment
from runs.contributions.l09_chmp7 import opening
from runs.contributions.l11_ankle2 import dimer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LemTether(BAF45Binding):
    source = "Assume 1/(U T) capture and 2 T exchange before stable core localization."


class LemJunction(CoreCommitment):
    source = "PMID 32494070. Borrow CHMP7 assembly 1/(U T) commitment on exposed spindle sites."


lem, tether, bare = states = tuple(cell.stock(cytosol, key, U) for key in (
    "mobile_membrane_lemd2", "lemd2_chromatin_banf1", "unoccupied_spindle_opening",
))
parts: tuple[Component, ...] = (
    LemTether(scaffold=lem, partner=dimer, assembled=tether),
    LemJunction(partial=tether, final=bare, complete=opening),
    RemodelerAccess(pool=tether).named("lemd2_tether_access"),
    RemodelerAccess(pool=dimer).named("banf1_dimer_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
