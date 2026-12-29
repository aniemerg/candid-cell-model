"""Let the existing first-mannose cohort exchange with DPM1 output.

O60762 RHEA:21184, PMID 10835346. l12_gmds owns mature DPM1/2/3
supply, loss, GDP-mannose use, GDP release and rapid ER flipping.
PMID 1978413 supports Dol-P-Man supply to mammalian GPI synthesis.
Treat the two existing luminal handles as portions of one carrier pool.
The initially preloaded PIG-M cohort can now support PIG-V and PIG-B,
and ongoing synthesis can replenish first transfer. Sum both portions
plus free and other glycan-linked dolichyl carriers for carrier balance.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l05_pigw import dpm
from runs.contributions.l08_glut1 import downhill
from runs.contributions.l12_pigb import donor


class LuminalMannoseMixing(Component):
    source = (
        "Assume equal accessible capacities and lateral redistribution "
        "at 1/T per unit excess, matching MannoseAccess. No second "
        "membrane flip or chemistry. Use existing donor allocations."
    )
    bulk: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    mobility = parameter(1 / T, nonnegative=True)
    supply = flow(source=bulk, target=first, rate=mobility * downhill.of(bulk, first), publish_total=True)
    return_to_bulk = flow(source=first, target=bulk, rate=mobility * downhill.of(first, bulk), publish_total=True)


parts: tuple[Component, ...] = (LuminalMannoseMixing(bulk=donor, first=dpm),)
start: dict[Stock, Quantity] = {}
