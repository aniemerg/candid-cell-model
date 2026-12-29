"""Conditional stability of the motile axoneme assumed by l12_spokes.

R03 Q8IYX7 IDA 533520, 533529. PMID 25673876: human SAXO1 Mn modules
associate with and stabilize microtubules, with axoneme length changes
in cultured cells. Model protection against track loss. No evidence here
for direct competition with a motor or a measured change in ATPase rate.
"""

from cellmodel import (
    Component, Flow, Quantity, Stock, T, U, control, cycle, flow, form, parameter,
    proportional, reads_amount, reads_flow, share, spend,
)
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l12_spokes import beat
from runs.nuclear_inventory import cell


class AxonemeProtection(Component):
    source = (
        "Assume one SAXO1 capacity equivalent shields one tract until release. "
        "Binding at unit inputs matches a 1 T IFT trip, residence 4 T. Compare "
        "loss 0.25/T with and without SAXO1 during a no-repair interval. "
        "Assume work scales with intact fraction at constant dynein density "
        "per original length, so detached arms contribute no beat demand."
    )
    exposed: Stock = reads_amount(U)
    stabilizer: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    lost: Stock = reads_amount(U)
    junction: Stock = reads_amount(U)
    # PMC6727744 sliding direction only. Assume at most a quarter
    # extra coupled work, half at one assembled 96 nm repeat unit.
    boost = parameter(0.25, nonnegative=True)
    demand: Flow = reads_flow(U / T)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    loss = parameter(0 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(exposed, capacity=ceiling * exposed, grant=proportional)
    bind = cycle(rate=capture * exposed * stabilizer,
                 per_cycle=[spend(1, exposed), spend(1, stabilizer), form(1, protected)])
    unbind = cycle(rate=release * protected,
                   per_cycle=[spend(1, protected), form(1, exposed), form(1, stabilizer)])
    erode = flow(source=exposed, target=lost, rate=loss * exposed)
    support = control(target=demand, replace=demand.baseline * (exposed + protected) / (1 * U)
                      * (1 + boost * junction / (1 * U + junction)))


exposed = cell.stock(cilium, "axoneme_exposed", U)
protected = cell.stock(cilium, "axoneme_saxo1", U)
lost = cell.stock(cilium, "axoneme_retired", U)
mobile = cell.stock(cilium, "saxo1_free", U)
junction = cell.stock(cilium, "doublet_cfap20_pacrg_repeat", U)
stability = AxonemeProtection(exposed=exposed, stabilizer=mobile, protected=protected,
                              junction=junction, lost=lost, demand=beat.hydrolysis)
parts: tuple[Component, ...] = (stability,)
# Normalized one-U capacity across exposed, protected and lost, conditional
# on a motile axoneme. No added stabilizer or arm motor in the default.
start: dict[Stock, Quantity] = {junction: 0 * U, exposed: 1 * U, protected: 0 * U, lost: 0 * U, mobile: 0 * U}
