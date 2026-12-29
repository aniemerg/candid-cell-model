"""Follow nucleoplasmic LAP2alpha at accessible chromatin.

P42166 is TMPO alpha. IDA 264370 places it on chromatin and IPI
264364/264365 links it to LMNA. PMC11417337 reports distinct roles
for chromatin and lamin interactions in fibroblasts. Track a soluble
nuclear lamin A/C cohort instead of assuming peripheral lamina binding.
Compare no available lamin with the 1 U reference.

Use pooled open chromatin to signal LAP2alpha recruitment. Assume
accessible templates sample an interacting subset, without assigning a
motif or excluding binding elsewhere. Allow lamin capture after recruitment
and chromatin release from either state. Equal release rates make total
occupancy independent of lamin when access ceilings are slack. Count
factor units in each state. No template is consumed or protected.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class Lap2Association(Component):
    source = (
        "P42166 IPI and IDA. Closed nuclear structural pools over 4 T. "
        "Assume effective 1:1 occupancy, 1 T capture at 1 U availability "
        "and 2 T baseline residence, borrowing shared reader timescales."
    )
    mobile: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    lamin: Stock = reads_amount(U)
    joint: Stock = reads_amount(U)
    arrival = parameter(1 / (U * T), nonnegative=True)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    departure = parameter(0.5 / T, nonnegative=True)
    recruit = flow(source=mobile, target=recruited, rate=arrival * signal * mobile)
    depart = flow(source=recruited, target=mobile, rate=departure * recruited)
    bind = cycle(
        rate=association * recruited * lamin,
        per_cycle=[spend(1, recruited), spend(1, lamin), form(1, joint)],
    )
    unbind = cycle(
        rate=release * joint,
        per_cycle=[spend(1, joint), form(1, recruited), form(1, lamin)],
    )
    disperse = cycle(
        rate=departure * joint,
        per_cycle=[spend(1, joint), form(1, mobile), form(1, lamin)],
    )


lap2a = cell.stock(nucleus, "soluble_lap2alpha", U)
recruited = cell.stock(nucleus, "chromatin_lap2alpha", U)
lamin = cell.stock(nucleus, "nucleoplasmic_lamin_ac", U)
joint = cell.stock(nucleus, "chromatin_lap2alpha_lamin_ac", U)
start: dict[Stock, Quantity] = {lap2a: 1 * U, recruited: 0 * U, lamin: 1 * U, joint: 0 * U}
association = Lap2Association(
    mobile=lap2a, signal=ac.opened, recruited=recruited, lamin=lamin, joint=joint,
)
parts: tuple[Component, ...] = (
    association, RemodelerAccess(pool=recruited).named("lap2a_exchange"),
    RemodelerAccess(pool=joint).named("lap2a_lamin_exchange"),
)
