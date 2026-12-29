"""Cytosolic entry to transsulfuration, ending at the CTH substrate.

Compare 1 U homocysteine with or without CBS activity during an external
serine pulse. Intracellular serine also drives alanine uptake through
l06_asct1.exchange.efflux. Each unit committed to cystathionine retains
one serine skeleton and one homocysteine equivalent.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l06_asct1 import serine
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SerineCondensation(Component):
    source = (
        "P35520 rows 247918 (IDA) and 248006 (cytosol HDA). PMC3365551 "
        "Table 3, purified full-length recombinant human CBS, apparent "
        "Km 1.41 mM serine and 1.04 mM homocysteine. Borrow at 1 U per "
        "mM as in ASCT1 and assume independent saturation. Effective active "
        "CBS includes PLP and constant allosteric state. Water is buffered. "
        "Synthetic turnover gives 0.25 U/T at both midpoints and 1 U CBS, "
        "comparable to ASCT1. Share excess serine demand above 2/T."
    )
    active: Stock = reads_amount(U)
    serine: Stock = reads_amount(U)
    hcy: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(serine, capacity=ceiling * serine, grant=proportional)
    turnover = parameter(1 / T, nonnegative=True)
    condense = cycle(
        rate=turnover * active * serine / (serine + 1.41 * U) * hcy / (hcy + 1.04 * U),
        per_cycle=[spend(1, serine), spend(1, hcy), form(1, product)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_cbs", U)
homocysteine = cell.stock(cytosol, "homocysteine", U)
cystathionine = cell.stock(cytosol, "cystathionine", U)
reaction = SerineCondensation(active=active, serine=serine, hcy=homocysteine, product=cystathionine)
supply = synthesis(active, 0.05 * U / T, source="Assume balanced supply at 1 U active CBS.")
loss = degradation(active, 0.05 / T, source="Synthetic 20 T lifetime as for ASCT1.")
parts: tuple[Component, ...] = (reaction, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U, homocysteine: 0 * U, cystathionine: 0 * U}
