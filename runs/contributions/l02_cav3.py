"""P56539. PMID 10988290 supports beta-dystroglycan tail binding.
PMID 21084288 reports reduced Cav3.2 peak current in HEK293 cells
coexpressing caveolin-3, without a corresponding Cav3.1 effect.
Test a muscle cohort where a finite scaffold position can engage
either partner. Mutual exclusion is a spatial assumption. Count
functional positions, leaving caveolin oligomer size unspecified.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_sarcolemma import docked
from runs.contributions import l08_cav32 as channel
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CaveolarCapture(Component):
    source = (
        "Assume one T capture at unit inputs and 2 T DAG1 residence. "
        "Permit resting pore capture alongside 4/T opening. Assume "
        "channel residence through inactivation, then 2 T release."
    )
    site: Stock = reads_amount(U)
    dag: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    ceiling = parameter(5 / T, nonnegative=True)
    site_access = share(site, capacity=limit * site, grant=proportional)
    pore_access = share(resting, capacity=ceiling * resting, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=capture * site * dag, per_cycle=[move(1, dag, held), spend(1, site)])
    detach = cycle(rate=off * held, per_cycle=[move(1, held, dag), form(1, site)])
    recruit = cycle(rate=capture * site * resting,
                    per_cycle=[move(1, resting, ready), spend(1, site)])
    release = cycle(rate=off * inactive,
                    per_cycle=[move(1, inactive, released), form(1, site)])


class CaveolarCurrent(channel.Cav32):
    source = (
        "Assume half effective permeability while held. Preserve "
        "gating and zinc response without inferring a pore mechanism."
    )


site, held, ready, opened, inactive = states = tuple(
    cell.stock(cytosol, "cav3_" + label, U)
    for label in ("available_site", "dag1_ln211", "cav32_ready", "cav32_open", "cav32_inactive")
)
parts: tuple[Component, ...] = (
    CaveolarCapture(site=site, dag=docked, held=held, resting=channel.ready,
                    ready=ready, inactive=inactive, released=channel.inactive),
    CaveolarCurrent(ready=ready, opened=opened, inactive=inactive, outside=channel.bath,
                    inside=channel.calcium, external_zinc=channel.zinc, permeability=0.5 / (U * T)),
)
# Vary laminin occupancy at matched calcium bath and zinc. Compare
# dystrophin recruitment and Ca entry. Sum states for scaffold total.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
