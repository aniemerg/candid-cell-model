"""TAp73 competes with GMNC for a finite FOXJ1 output.

R-HSA-9960947 and PMC4911929. Airway occupancy, reporter and
expression data support positive input. Select the activating
tetramer in a multiciliated precursor and assume mutually exclusive
productive states at the promoter scale. Physical overlap of DNA
sites is unresolved. Both states have equal assumed output per
occupied promoter with the original 0.001 U total weight.

Compare limiting GMNC at 0 and 0.1 U TAp73. The same tetramer
could enter MIR34B/C or TP73 feedback. FOXJ1 output now feeds
DNAI1 without requiring GMNC occupancy at FOXJ1. At saturation
an exchange of activators need not raise total transcription.
Count bound once for promoter and four times for TAp73 chains.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l07_foxj1 as f, l07_tap73 as p, transcription as tx
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


dock, = (part for part in f.parts if isinstance(part, f.AirwayDock) and part.free is f.assembled)
output, = (part for part in f.parts if isinstance(part, f.AirwayOutput) and part.available is dock.bound)
bound = cell.stock(nucleus, "foxj1_promoter_tap73_tetramer", U)
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=dock.vacant).named("foxj1_promoter_access"),
    f.AirwayDock(free=p.four, vacant=dock.vacant, bound=bound, opened=ac.opened,
                 closed=ac.closed).named("tap73_foxj1_capture"),
    f.AirwayOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                   available=bound, message=output.message).named("tap73_foxj1_expression"),
)
start: dict[Stock, Quantity] = {bound: 0 * U}
