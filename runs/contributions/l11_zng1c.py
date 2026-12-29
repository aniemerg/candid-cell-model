"""Follow a soluble metal-transfer cycle instead of inferring membrane traffic.

Supply apo METAP1 and free ZNG1C together. Monitor lysosomal zinc uptake
and GTP use. Mobile + lysosomal + chaperone-bound + activated METAP1
counts the traced zinc pulse. Count only the missing catalytic zinc, with
other metal sites preoccupied. Stop before substrate cleavage and assume
negligible loss of either form of METAP1 during the activation pulse.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l08_zinc import mobile
from runs.contributions.l10_cyclase import gtp, gdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ZincHandoff(Component):
    source = (
        "R03 Q5JTY5 rows 467714 (ISS), 851918 and 881510 (IBA). "
        "PMID 35584675, human and fungal interactions and GTP-dependent "
        "transfer in yeast. Borrow mechanism for human ZNG1C as a paralog "
        "hypothesis. Pool zinc and GTP binding, then release one GDP "
        "after productive delivery. Ignore phosphate, water and abortive "
        "hydrolysis. Match the illustrative lysosomal zinc demand at unit "
        "GTP and chaperone. Assume one-T handoff at unit apo target."
    )
    free: Stock = reads_amount(U)
    zinc: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    delivery = parameter(1 / (U * T), nonnegative=True)
    # Reserve twice the unit-input loading capacity before rationing.
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(free, capacity=ceiling * free, grant=proportional)
    load = cycle(
        rate=capture * free * zinc * donor,
        per_cycle=[spend(1, free), spend(1, zinc), spend(1, donor), form(1, loaded)],
    )
    transfer = cycle(
        rate=delivery * loaded * apo,
        per_cycle=[move(1, apo, active), move(1, loaded, free), form(1, product)],
        publish_extent=True,
    )


free = cell.stock(cytosol, "free_zng1c", U)
loaded = cell.stock(cytosol, "zng1c_zn_gtp", U)
apo = cell.stock(cytosol, "apo_metap1", U)
active = cell.stock(cytosol, "zinc_loaded_metap1", U)
handoff = ZincHandoff(
    free=free, zinc=mobile, donor=gtp, loaded=loaded, apo=apo, active=active, product=gdp,
)
supply = synthesis(free, 0 * U / T, source="Optional pulse without continued synthesis.")
loss = degradation(free, 0.1 / T, source="Assume 10 T free lifetime with bound protection.")
parts: tuple[Component, ...] = (handoff, supply, loss)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, loaded, apo, active)}
