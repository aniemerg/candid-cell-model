"""At equal noncardiac SERCA2b compare ER filling and TMCO1 leak
with and without neuronal pTUNAR. Include the occupied state in both
protein inventories. Transfer two cytosolic calcium per ATP consumed
and release one ADP and phosphate. No RNA regulatory activity assumed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_tmem64 import pump, calcium, stored, transport, atp_c, adp_c, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class TunarPump(Component):
    source = (
        "A0A1B0GTB2 PMID 34513312 neural ER localization, SERCA2 "
        "association and decreased cytosolic calcium suggest activation. "
        "Select SERCA2b with one bound pTUNAR, excluding simultaneous "
        "TMEM64. Borrow its 1 T unit encounter, 1 T residence and "
        "hypothetical 1.5-fold gain. Set gain to one to isolate binding. "
        "Use the same calcium response and ATP cost, buffered protons. "
        "Assume binding protects both partners from free turnover."
    )
    enzyme: Stock = reads_amount(U)
    regulator: Stock = reads_amount(U)
    complex: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    gain = parameter(1.5, nonnegative=True)
    bind = cycle(rate=association * enzyme * regulator,
                 per_cycle=[move(1, enzyme, complex), spend(1, regulator)])
    detach = cycle(rate=release * complex, per_cycle=[move(1, complex, enzyme), form(1, regulator)])
    uptake = cycle(
        rate=transport.turnover * gain * complex * atp * free * free
        / (transport.half * transport.half + free * free),
        per_cycle=[move(2, free, lumen), move(1, atp, adp), form(1, pi)], publish_extent=True,
    )


free = cell.stock(cytosol, "er_ptunar", U)
held = cell.stock(cytosol, "ptunar_serca2b", U)
parts: tuple[Component, ...] = (
    TunarPump(enzyme=pump, regulator=free, complex=held, free=calcium, lumen=stored,
              atp=atp_c, adp=adp_c, pi=phosphate_c),
    Access(pool=free).named("ptunar_access"),
    synthesis(free, 0 * U / T, source="Optional ER-delivered pTUNAR supply."),
    degradation(free, 0.02 / T, source="Borrow 50 T lifetime from free SERCA2b."),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
