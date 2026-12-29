"""Test a possible WASH contribution to early endosomal tubule scission.

R03 CPX-1176, ComplexTab row 368, ECO:0005547 (inference). Count intact
WASH6P/WASHC2A complexes only. Q12768(0), Q2M389(0), Q641Q2(0), Q9NQA3(0),
Q9Y3C0(0) leave multiplicities unresolved. All rates and starts are synthetic.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l01_arp as arp
from runs.contributions.destinations import filament
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class WashStimulation(Component):
    source = (
        "CPX-1176 Description and Complex properties. Assume retromer recruitment "
        "already occurred and pool signal-dependent VCA exposure into one step. "
        "Approximate stimulation as extra recruitment onto existing filament "
        "sides under the common Arp2/3 limit. The shared branching and detachment "
        "rules handle all recruited complexes irrespective of activator."
    )
    inhibited: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    sides: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    signal = parameter(0.8 / T, nonnegative=True)
    promotion = parameter(1.2 / (U * U * T), nonnegative=True)
    activate = flow(source=inhibited, target=exposed, rate=signal * inhibited)
    stimulate = flow(
        source=mobile, target=engaged, rate=promotion * exposed * sides * mobile,
        publish_total=True,
    )


class TubuleSeparation(Component):
    source = (
        "CPX-1176 Description suggests production and/or scission. Test only "
        "scission of a pre-existing cohort. Use pooled filament as a proxy "
        "for local patch availability, allowing background actin to contribute. "
        "Patch geometry, force and endosomal specificity remain unresolved."
    )
    polymer: Stock = reads_amount(U)
    attached: Stock = reads_amount(U)
    detached: Stock = reads_amount(U)
    sensitivity = parameter(0.5 / (U * T), nonnegative=True)
    separate = flow(source=attached, target=detached, rate=sensitivity * polymer * attached)


inhibited = cell.stock(cytosol, "cpx1176_inhibited", U)
exposed = cell.stock(cytosol, "cpx1176_exposed", U)
attached = cell.stock(cytosol, "early_endosome_attached_tubules", U)
detached = cell.stock(cytosol, "early_endosome_detached_tubules", U)
wash = WashStimulation(
    inhibited=inhibited, exposed=exposed, sides=filament, mobile=arp.free, engaged=arp.bound,
)
scission = TubuleSeparation(polymer=filament, attached=attached, detached=detached)
parts: tuple[Component, ...] = (wash, scission)
# Add variant complexes only in the comparison. Endogenous abundance is unknown.
start: dict[Stock, Quantity] = {inhibited: 0 * U, exposed: 0 * U, attached: 1 * U, detached: 0 * U}
