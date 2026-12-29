"""Q5VU97. Surface CACHD1 joins ready Cav3.1 and raises its calcium throughput.

PMID 30181139 (heterologous cells and rat hippocampal neurons):
CACHD1 sits close to Cav3.1 at the surface, raises its surface
presence, raises peak current density and maximal conductance of
Cav3.1, Cav3.2 and Cav3.3 where alpha2delta-1 does not, and the
current to gating-charge comparison points to higher open
probability. The abstract gives no values.

A free surface CACHD1 takes one ready l08_cav31 channel. The pair
opens and inactivates on the Cav3.1 scheme with more calcium moved
per open channel, then the inactive channel returns to the Cav3.1
inactive pool and CACHD1 is free again. Each entry relocates one
bath calcium into the cytosolic pool read by SERCA, PMCA and the
other calcium consumers. Compare those at equal ready Cav3.1 and
bath across CACHD1 supply.

Not represented: the rise in surface Cav3.1, because the cell has no
Cav3.1 delivery or removal to act on, the Cav3.2 and Cav3.3 pairs,
and any Wnt receptor contact (PMID 38158856 reports Wnt-related
expression changes on depletion, no binding). Count one CACHD1 and
one pore chain per associated state. Implemented without execution,
illustrative U,T scale.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_cav31 import Cav31, bath, calcium, inactive as spent, ready as resting
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CachdAssociation(Component):
    source = (
        "PMID 30181139 proximity at the surface. Assumed as for the "
        "l02_cav3 scaffold: 1 T capture at unit inputs beside the "
        "4/T opening, residence through inactivation, then 2 T "
        "release. One CACHD1 per channel."
    )
    partner: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    recruit = cycle(rate=capture * partner * resting,
                    per_cycle=[move(1, resting, ready), spend(1, partner)], publish_extent=True)
    release = cycle(rate=off * inactive,
                    per_cycle=[move(1, inactive, released), form(1, partner)])


class CachdCurrent(Cav31):
    source = (
        "PMID 30181139 higher peak current density, maximal "
        "conductance and likely open probability. Assumed: 1.5 times "
        "the Cav3.1 calcium transfer per open channel with unchanged "
        "4/T opening and 2/T inactivation. The factor is a "
        "placeholder for the unreported fold change."
    )


free, ready, opened, inactive = states = tuple(cell.stock(cytosol, name, U) for name in (
    "surface_cachd1", "cachd1_cav31_ready", "cachd1_cav31_open", "cachd1_cav31_inactive"))
parts: tuple[Component, ...] = (
    CachdAssociation(partner=free, resting=resting, ready=ready, inactive=inactive,
                     released=spent).named("l08b_cachd1_cav31_association"),
    CachdCurrent(ready=ready, opened=opened, inactive=inactive, outside=bath, inside=calcium,
                 permeability=1.5 / (U * T)).named("l08b_cachd1_cav31_current"),
    # Capture and loss draw on free CACHD1. Ready Cav3.1 keeps its
    # policy in l08_cav31.
    Access(pool=free).named("l08b_cachd1_free_access"),
    synthesis(free, 0 * U / T, source="Optional surface CACHD1 supply."),
    degradation(free, 0.1 / T, source="Assume a 10 T surface lifetime while unpaired."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
