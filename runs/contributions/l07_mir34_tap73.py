"""TAp73 and p53 use one shared MIR34B/C locus.

R-HSA-9961211, PMID 27257214. Borrow positive occupancy and expression
from human and mouse multiciliogenesis evidence. Model one productive
tetramer at a time, assuming overlapping transcriptional access without
assigning an identical DNA contact. Keep the existing conditional
0.001 U airway locus. Do not activate MIR34A or add mature guides.

At limited p53 compare zero and 0.1 U TAp73 tetramers. Capture can
divert tetramers from GMNC feedback while raising the paired primary
RNA available for cropping, Dicer and AGO2-mediated NOTCH1 repression.
Count four TAp73 chains in bound and one locus across vacant, p53
and TAp73 states. Each completed primary RNA can supply one B and
one C guide after the two Dicer events.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l05_mir34_loci as mir, l07_tap73 as p, transcription as tx
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class Mir34Dock(p.AirwayDock):
    source = "R-HSA-9961211. Assume FOXJ1 accessibility and 2 T residence for TAp73."


vacant, _, primary = mir.loci["bc"]
bound = cell.stock(nucleus, "mir34bc_tap73_tetramer", U)
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=p.four).named("tap73_tetramer_access"),
    RemodelerAccess(pool=vacant).named("mir34bc_locus_access"),
    Mir34Dock(free=p.four, vacant=vacant, bound=bound, opened=ac.opened, closed=ac.closed),
    mir.m.MNTTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                      available=bound, message=primary).named("mir34bc_tap73_primary"),
)
start: dict[Stock, Quantity] = {bound: 0 * U}
