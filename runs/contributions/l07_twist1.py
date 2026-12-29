"""TWIST1 changes E47 stoichiometry at a shared CDH1 footprint.

R-HSA-9765049. doi:10.7554/eLife.01197 Fig 5 mouse embryonic stem
cell comparison supports Cdh1 repression by a tethered Twist1-E47
pair. Borrow direction for a conditional developmental cohort. Assume
a reversible human heterodimer can occupy the same functional site
as E47 homodimers. Do not infer a developmental outcome.

At limiting E47 this branch requires one E47 instead of two per
repressed promoter. Count either complex once in the CDH1 balance.
ID1 competes for the same E47 chains. Released sites rejoin the
existing transcription and export pathway.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions.l07_e47 import chain, E47Footprint, vacant
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class TwistPairing(BAF45Binding):
    source = "Assume 1/(U T) and 0.5/T exchange as for ID1, with a closed TWIST1 pulse."


class TwistOccupancy(E47Footprint):
    source = "R-HSA-9765049. Assume E47 homodimer accessibility and residence."


twist = cell.stock(nucleus, "free_twist1", U)
pair = cell.stock(nucleus, "twist1_e47", U)
bound = cell.stock(nucleus, "cdh1_twist1_e47", U)
parts: tuple[Component, ...] = (
    TwistPairing(scaffold=chain, partner=twist, assembled=pair),
    TwistOccupancy(free=pair, vacant=vacant, bound=bound, opened=ac.opened, closed=ac.closed),
    RemodelerAccess(pool=pair).named("twist1_e47_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (twist, pair, bound)}
