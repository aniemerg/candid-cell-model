"""Q9BU02 RHEA:11744. Cytosolic thiamine triphosphatase.

UniProt cites PMID 23707715, mammalian 25-kDa enzyme, for apparent
ThTP Km 8 µM and Vmax 59 µmol/min/mg. Assume 100 µM/U locally,
giving 0.08 U half saturation. Count one terminal phosphate released,
two retained in the TPK1 product pool. SLC25A19 can now exchange this
cofactor for matrix thiamine monophosphate and supply apo PDC without
new UTP expenditure. No endogenous ThTP supply inferred.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs.contributions.l06_tpk1 import tpp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ThiamineRecovery(Component):
    source = (
        "Assume buffered water, protons and permissive Mg. "
        "Use illustrative 1/T turnover per active unit because the "
        "protein mass and T-to-minute conversions are unspecified."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    recover = cycle(
        rate=turnover * enzyme * substrate / (0.08 * U + substrate),
        per_cycle=[spend(1, substrate), form(1, product), form(1, pi)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_thtpa", U)
thtp = cell.stock(cytosol, "thiamine_triphosphate", U)
reaction = ThiamineRecovery(enzyme=active, substrate=thtp, product=tpp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.1 * U / T, source="Assume balanced maturation at 1 U active enzyme."),
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, thtp: 0 * U}
