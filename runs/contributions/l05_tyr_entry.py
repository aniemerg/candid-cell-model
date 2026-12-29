"""MAR06874 RHEA:18118. Place reaction on the luminal side
with the existing TYR pool. JBC S002192581736458X reports mouse
melanosome tyrosine uptake Km 54 micromolar. Use a conditional
effective carrier, symmetric exchange with equal effective volumes.
PMID 10904869 human recombinant TYR tyrosine Km 0.17 mM. Map both
at assumed 1 mM/U. Borrow l06_tyr acid and oxygen responses with
one turnover/T at saturation. Assume primed enzyme and dilute
other phenols. One tyrosine and one oxygen give one quinone for
dopachrome formation. Buffer water. Compare DCT and TAT flux.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import flow, move
from runs.contributions.l05_dtd1 import l_tyr
from runs.contributions.l06_tyr import melanosome, active, product, acid, oxygen
from runs.contributions.l09_turnover import Access


class MelanosomeTyrosine(Component):
    source = __doc__
    carrier: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    l_tyr: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    transport = parameter(1 / T, nonnegative=True)
    midpoint = parameter(0.054 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    km = parameter(0.17 * U, within=(0.001, 1000))
    _exchange = transport * carrier / (midpoint + l_tyr + lumen)
    enter = flow(source=l_tyr, target=lumen, rate=_exchange * l_tyr)
    leave = flow(source=lumen, target=l_tyr, rate=_exchange * lumen)
    oxidize = cycle(
        rate=turnover * active * lumen / (km + lumen) * oxygen / (1 * U + oxygen)
             / (1 + acid / (1 * U)),
        per_cycle=[move(1, lumen, product), spend(1, oxygen)], publish_extent=True,
    )


carrier = cell.stock(melanosome, "neutral_tyrosine_transport_sites", U)
lumen = cell.stock(melanosome, "l_tyrosine", U)
reaction = MelanosomeTyrosine(
    carrier=carrier,
    lumen=lumen,
    l_tyr=l_tyr,
    active=active,
    acid=acid,
    oxygen=oxygen,
    product=product,
)
parts: tuple[Component, ...] = (reaction, Access(pool=lumen).named("melanosomal_tyrosine_access"), *(
    process for enzyme in (carrier,) for process in (
        synthesis(enzyme, 0 * U / T, source="Optional melanocyte transport capacity."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    carrier: 0 * U,
    lumen: 0 * U,
}
