"""Q14571 RHEA:29671. Optional reticular IP3R2 homotetramers.
PMC3556037 Table 1, recombinant DT40 calcium release pEC50 values
7.06 (type 1) and 6.84 (type 2). Use 10**0.22 ≈ 1.66 as a conditional
horizontal shift of the IP3R1 gating curve, giving 0.166 U site scale.
Expression differed across lines. This does not estimate binding Kd
or imply universal subtype ordering.

At equal folded subunit pulses and IP3 input compare SERCA recovery
demand. Four subunits per closed or open channel. Each Ca released
moves from the common finite store to cytosol. As in IP3R1, neglect
protein turnover over the assembly pulse. Hepatocyte half-lives in
hours cannot set a loss coefficient per T.
"""

from cellmodel import Component, Quantity, Stock, U, flow, parameter
from runs.contributions.l05_itpr1 import Ip3Release, calcium, ip3, stored
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TypeTwoRelease(Ip3Release):
    source = (
        "Borrow type 1 assembly, opening, closure and conductance. "
        "Assume permissive calcium, negligible ligand depletion and "
        "independent binding to four required sites. Omit mixed tetramers."
    )
    midpoint = parameter(0.166 * U, within=(0.001, 1000))
    occupancy = Ip3Release.ligand / (Ip3Release.ligand + midpoint)
    _pair = occupancy * occupancy
    gate = flow(source=Ip3Release.closed, target=Ip3Release.opened,
                rate=Ip3Release.activation * Ip3Release.closed * _pair * _pair)


single = cell.stock(cytosol, "reticular_itpr2_subunits", U)
closed = cell.stock(cytosol, "itpr2_closed_tetramers", U)
opened = cell.stock(cytosol, "itpr2_open_tetramers", U)
channel = TypeTwoRelease(single=single, closed=closed, opened=opened,
                         ligand=ip3, store=stored, cytoplasm=calcium)
parts: tuple[Component, ...] = (channel,)
start: dict[Stock, Quantity] = {single: 0 * U, closed: 0 * U, opened: 0 * U}
