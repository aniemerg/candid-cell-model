"""At fixed luminal L-DOPA and glucose vary SLC45A2 and active TYR.
Follow oxygen remaining for other oxidases. Each oxygen converts
two DOPA to two quinones. Stop at quinone formation without inferring
pigment yield. No transfer from the cytosolic TH pool is assumed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l08_bloc3 import melanosome
from runs.contributions.l08_slc45a2 import acid
from runs.contributions.l10_maoa import oxygen
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DopaOxidation(Component):
    source = (
        "P14679 RHEA:34287 PMID 28661582. PMID 10904869 recombinant "
        "human TYR apparent DOPA Km 0.36 mM, activity optimum pH 7.5. "
        "Assume 1 mM/U for luminal DOPA. PMID 32966160 motivates "
        "a monotone acidity penalty on the acidic side, half at 1 U "
        "exchangeable acid, no absolute pH mapping. Rapid O2 exchange, "
        "assumed 1 U half-scale, maximal two DOPA/T per copper-loaded "
        "enzyme, buffered product water."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    quinone: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    protons: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    km = parameter(0.36 * U, within=(0.001, 1000))
    oxidize = cycle(
        rate=turnover * enzyme * substrate / (km + substrate) * gas / (gas + 1 * U)
             / (1 + protons / (1 * U)),
        per_cycle=[move(2, substrate, quinone), spend(1, gas)], publish_extent=True,
    )


active = cell.stock(melanosome, "active_tyr", U)
dopa = cell.stock(melanosome, "l_dopa", U)
product = cell.stock(melanosome, "l_dopaquinone", U)
parts: tuple[Component, ...] = (
    DopaOxidation(enzyme=active, substrate=dopa, quinone=product, gas=oxygen, protons=acid),
    synthesis(active, 0 * U / T, source="Optional mature TYR delivery."),
    degradation(active, 0.05 / T, source="Assume 20 T residence exceeds initial substrate pulse."),
)
start: dict[Stock, Quantity] = {active: 0 * U, dopa: 0 * U, product: 0 * U}
