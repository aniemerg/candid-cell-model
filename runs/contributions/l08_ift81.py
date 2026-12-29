"""Resolve the available site used by l06_ift74 without a new transit route.

Q8WYA0 rows 579918 and 579925. PMID 23990561 reports cooperative
contributions of IFT81 and IFT74 to tubulin recognition and a 0.9 µM Kd
for their joint binding module. Borrow that equilibrium scale for the
capture gate, assuming 1 U free tubulin represents 1 µM locally. This
is not the affinity between IFT74 and IFT81. Assume the added subunit
cohorts pair once and remain together over repeated train turnover.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l06_ift74 import empty, soluble, traffic
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Ift81Supply(Component):
    source = (
        "Assume one available joint site per 1:1 pair and a 1 T pairing "
        "time at unit partner abundance. Use rapid-equilibrium occupancy "
        "as an upper bound on the existing load request. Preserve the "
        "low-tubulin slope using the original binding parameter. Only "
        "committed cargo is debited, no extra bound tubulin stock."
    )
    ift74: Stock = reads_amount(U)
    ift81: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    tubulin: Stock = reads_amount(U)
    pairing = parameter(1 / (U * T), nonnegative=True)
    kd = parameter(0.9 * U)
    assemble = cycle(
        rate=pairing * ift74 * ift81,
        per_cycle=[spend(1, ift74), spend(1, ift81), form(1, sites)],
        publish_extent=True,
    )
    availability = share(
        sites, capacity=traffic.binding * kd * sites * tubulin / (kd + tubulin), grant=proportional,
    )


ift74 = cell.stock(cytosol, "unpaired_ift74", U)
ift81 = cell.stock(cytosol, "unpaired_ift81", U)
assembly = Ift81Supply(ift74=ift74, ift81=ift81, sites=empty, tubulin=soluble)
parts: tuple[Component, ...] = (assembly,)
# Existing 0.25 U assembled sites remain. For a de novo comparison, seed
# empty at zero and vary IFT81 at fixed IFT74 and soluble tubulin. Count
# empty + loaded + returning in both subunit balances.
start: dict[Stock, Quantity] = {ift74: 0 * U, ift81: 0 * U}
