"""Follow base recovery at the ER and renewed demand for SPHK2.

Compare 1 U sphinganine phosphate with and without SGPP1 activity.
Each molecule recovered for rephosphorylation initially diverts one
SGPL1 substrate from phosphoethanolamine production and releases one Pi.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l06_sphk2 import phosphate, sphinganine
from runs.contributions.l09_sphingosine import lipid, s1p
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BaseRecovery(Component):
    source = (
        "Q9BX95 ER membrane, RHEA:27514. PMID 12815058 found increased "
        "activity on both S1P and dihydro-S1P in human SGPP1 expression "
        "assays. Assume rapid exchange across ER leaflets with cytosolic "
        "pools, buffered solvent, equal 1 U half-saturation and shared "
        "active site. Assume 2/T turnover so 1 U isolated substrate at "
        "unit enzyme gives the unit SGPL1 flux. Divide demand above "
        "two pool equivalents per T proportionally."
    )
    enzyme: Stock = reads_amount(U)
    saturated: Stock = reads_amount(U)
    unsaturated: Stock = reads_amount(U)
    dha: Stock = reads_amount(U)
    sph: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(saturated, capacity=ceiling * saturated, grant=proportional)
    turnover = parameter(2 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    recover_dha = cycle(
        rate=turnover * enzyme * saturated / (half + saturated + unsaturated),
        per_cycle=[spend(1, saturated), form(1, dha), form(1, pi)],
        publish_extent=True,
    )
    recover_sph = cycle(
        rate=turnover * enzyme * unsaturated / (half + saturated + unsaturated),
        per_cycle=[spend(1, unsaturated), form(1, sph), form(1, pi)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "er_active_sgpp1", U)
recovery = BaseRecovery(enzyme=active, saturated=phosphate, unsaturated=s1p, dha=sphinganine, sph=lipid, pi=phosphate_c)
supply = synthesis(active, 0.05 * U / T, source="Assume steady delivery at unit abundance.")
loss = degradation(active, 0.05 / T, source="Assume 20 T mean lifetime as for SGPL1.")
parts: tuple[Component, ...] = (recovery, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U}
