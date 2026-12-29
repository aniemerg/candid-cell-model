"""Q96D15/P29122. PMID 16433634 reports transient RCN3 association
with proPACE4 and enhanced maturation and secretion. Select the
secreted PACE4A-I cohort in the ER lumen. Buffer calcium. Assume
one early autocleavage per precursor and release of RCN3 before
export. Keep cleaved proregion associated until pericellular arrival,
pooling any intervening processing and prodomain breakdown.

Compare corin activation and ANP release across RCN3 inputs with
matched proPACE4 instead of direct active supply. Count one RCN3
in the ER complex, one PCSK6 through every transit state and
one proregion equivalent retired per active enzyme delivered.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.l02_pcsk6 import enzyme
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PaceMaturation(Component):
    source = (
        "Assume 1 T unit binding and 2 T escape. Test 1 T assisted "
        "versus 4 T spontaneous processing. No derivation of rate "
        "ratios from expression comparisons. Borrow 2 T secretion."
    )
    chaperone: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    cleaved: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    fragments: Stock = reads_amount(U)
    bind = parameter(1 / (U*T), nonnegative=True)
    off = parameter(0.5/T, nonnegative=True)
    basal = parameter(0.25/T, nonnegative=True)
    assisted = parameter(1/T, nonnegative=True)
    dispatch = parameter(0.5/T, nonnegative=True)
    capture = cycle(rate=bind * chaperone * precursor, per_cycle=[move(1, precursor, bound), spend(1, chaperone)])
    escape = cycle(rate=off * bound, per_cycle=[move(1, bound, precursor), form(1, chaperone)])
    slow = flow(source=precursor, target=cleaved, rate=basal * precursor)
    mature = cycle(rate=assisted * bound, per_cycle=[move(1, bound, cleaved), form(1, chaperone)])
    deliver = cycle(rate=dispatch * arrived, per_cycle=[move(1, arrived, active), form(1, fragments)],
                    publish_extent=True)


rcn3, precursor, bound, cleaved, loaded, outbound, arrived, fragments = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "er_rcn3", "er_propace4", "er_rcn3_propace4", "er_cleaved_pace4",
        "copii_pace4", "outbound_pace4", "golgi_pace4", "retired_pace4_proregion",
    )
)
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (
    PaceMaturation(chaperone=rcn3, precursor=precursor, bound=bound, cleaved=cleaved,
                   arrived=arrived, active=enzyme, fragments=fragments),
    Budding(cargo=cleaved, capacity=free, loaded=loaded, outbound=outbound,
            arrived=arrived).named("pace4_export"),
    *(Access(pool=s).named(name) for s, name in (
        (rcn3, "rcn3_access"), (precursor, "propace4_access"), (bound, "propace4_release"),
    )),
    synthesis(rcn3, 0 * U/T, source="Optional luminal RCN3 supply."),
    degradation(rcn3, 0.1/T, source="Assume 10 T mean residence for free RCN3."),
    SharedDraw(pool=loaded).named("cytosol_copii_pace4_shared_draw"),
    SharedDraw(pool=arrived).named("cytosol_golgi_pace4_shared_draw"),
    SharedDraw(pool=outbound).named("cytosol_outbound_pace4_shared_draw"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
