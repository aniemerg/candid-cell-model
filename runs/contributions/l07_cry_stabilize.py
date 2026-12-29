"""CRY protects an optional cytosolic CLOCK-BMAL1 pool from loss.

R-HSA-549355, mouse inference. A cytosolic CLOCK pulse competes
for newly translated BMAL1 before CK2-dependent entry. Assume one
CRY equivalent shields one unphosphorylated dimer from dissociation
and turnover. Allow rapid nuclear access of the ternary complex to
the DBP promoter, a conditional extrapolation of the proposed traffic.
Approximate weak activity as negligible. Only the free dimer can decay.

Track unmodified BMAL1 through free, paired, protected and DBP-bound
states. Count CRY in the last two states and include occupied DBP
in promoter balance. Sequestering free CRY can relieve PER repression
even as competition for DBP limits its productive occupancy.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l07_arntl import nascent
from runs.contributions.l07_clock import cry
from runs.contributions.l07_dbp import site
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class UnmodifiedPair(BAF45Binding):
    source = "Borrow nuclear CLOCK pairing 1/(U T) and assume 2 T residence."


class CryShield(BAF45Binding):
    source = "R-HSA-549355. Borrow l07_clockac CRY encounter and dissociation scale."


class WeakCompetitor(BAF45Binding):
    source = "Assume 1/(U T) effective nuclear encounter and 2 T occupancy, including return."


clock = cell.stock(cytosol, "unmodified_cytosolic_clock", U)
pair = cell.stock(cytosol, "unmodified_clock_bmal1", U)
protected = cell.stock(cytosol, "cry_unmodified_clock_bmal1", U)
occupied = cell.stock(nucleus, "dbp_cry_unmodified_clock_bmal1", U)
parts: tuple[Component, ...] = (
    UnmodifiedPair(scaffold=clock, partner=nascent, assembled=pair),
    CryShield(scaffold=pair, partner=cry, assembled=protected),
    WeakCompetitor(scaffold=protected, partner=site, assembled=occupied),
    RemodelerAccess(pool=pair).named("unmodified_pair_access"),
    RemodelerAccess(pool=protected).named("protected_clock_access"),
    RemodelerAccess(pool=site).named("dbp_promoter_access"),
    degradation(pair, 0.1 / T, source="Assume 10 T mean lifetime as for nascent BMAL1."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (clock, pair, protected, occupied)}
