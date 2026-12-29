"""Q8NCS7 RHEA:75463, human surface SLC44A5. PMID 40972734
apparent choline uptake Km 21 µM equals 0.21 U at the 100 µM/U
mapping shared with FLVCR2. Vmax per mg total protein does not
determine turnover per active carrier. Omit alternative substrates.

Compare CHKB flux and MCT4 proton availability with and without a
CTL5 pulse at fixed bath choline. Each net choline entering returns
one proton equivalent under the assumed CTL1 coupling. SLC44A2 and
SLC25A48 already allocate choline on opposite sides.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_slc44a1 import choline, outside, h_in, h_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Ctl5(Component):
    source = (
        "Assume symmetric exchange, equal volumes and one proton per "
        "choline since coupling is unresolved. Match CTL1 1/T turnover "
        "and 1 U proton scale. Net demand before allocation is zero "
        "when opposing substrate activity products coincide."
    )
    sites: Stock = reads_amount(U)
    co: Stock = reads_amount(U)
    ci: Stock = reads_amount(U)
    ho: Stock = reads_amount(U)
    hi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    km = parameter(0.21 * U, within=(0.001, 1000))
    _available = turnover * sites / (km + co + ci) / (1 * U + hi + ho)
    enter = cycle(rate=_available * co * hi, per_cycle=[move(1, co, ci), move(1, hi, ho)],
                  publish_extent=True)
    leave = cycle(rate=_available * ci * ho, per_cycle=[move(1, ci, co), move(1, ho, hi)],
                  publish_extent=True)


carrier = cell.stock(cytosol, "surface_slc44a5", U)
route = Ctl5(sites=carrier, co=outside, ci=choline, hi=h_in, ho=h_out)
parts: tuple[Component, ...] = (
    route,
    synthesis(carrier, 0 * U / T, source="Optional membrane pulse."),
    degradation(carrier, 0.1 / T, source="Borrow CTL2 10 T mean residence."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U}
