"""Q9BU02 RHEA:11744. Cytosolic thiamine triphosphatase.

UniProt cites PMID 23707715, mammalian 25-kDa enzyme, for apparent
ThTP Km 8 µM and Vmax 59 µmol/min/mg. Assume 100 µM/U locally,
giving 0.08 U half saturation. Count one terminal phosphate released,
two retained in the TPK1 product pool. SLC25A19 can now exchange this
cofactor for matrix thiamine monophosphate and supply apo PDC without
new UTP expenditure. MAR04207. Compare TKT loading with and without
the optional AK1 route. A completed phosphorylation and hydrolysis
pair preserves the thiamine pool and converts one ADP into AMP and Pi.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend,
)
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_ak1 import active as ak1, adp_c, amp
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


class MuscleThiamineExchange(Component):
    source = (
        "PMID 2551298 porcine muscle AK1 reversible ThDP + ADP exchange. "
        "Borrow apparent Km 0.83 mM ThDP at THTPA 0.1 mM/U and 43 µM "
        "ADP at AK1 1 mM/U. Assume equal product scales and unit equilibrium "
        "in amounts with Mg buffered. Human contribution unknown, default "
        "off. Compare 0.003/T, one percent of illustrative AK1 capacity."
    )
    sites: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    tri: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    turnover = parameter(0 / T, nonnegative=True)
    _rate = turnover * sites / ((8.3 * U + di + tri) * (0.043 * U + adp + amp))
    forward = cycle(rate=_rate * di * adp,
                    per_cycle=[move(1, di, tri), move(1, adp, amp)], publish_extent=True)
    reverse = cycle(rate=_rate * tri * amp,
                    per_cycle=[move(1, tri, di), move(1, amp, adp)], publish_extent=True)


active = cell.stock(cytosol, "active_thtpa", U)
thtp = cell.stock(cytosol, "thiamine_triphosphate", U)
reaction = ThiamineRecovery(enzyme=active, substrate=thtp, product=tpp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (
    reaction,
    MuscleThiamineExchange(sites=ak1, di=tpp_c, tri=thtp, adp=adp_c, amp=amp),
    Access(pool=thtp).named("thiamine_triphosphate_access"),
    synthesis(active, 0.1 * U / T, source="Assume balanced maturation at 1 U active enzyme."),
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, thtp: 0 * U}
