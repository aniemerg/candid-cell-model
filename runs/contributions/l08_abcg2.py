"""Human-GEM MAR09910. Select ABCG2 from PMID 17145775
(mouse mammary secretion and transporter studies) for the active
export step. Keep SLC52A2 as facilitated transport at the supply
side. Use the GEM one ATP cost as an effective assumption per
vitamin transferred, with water and protons buffered. The ABCG2
hydrolysis ratio for this substrate is unresolved.

During a lactating epithelial pulse compare RFK conversion at fixed
basolateral vitamin supply. Sum free vitamin, secreted vitamin and
FMN equivalents including downstream conversions. Exclude the
separate FAD secretory route and avoid reuptake from the apical side.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l08_riboflavin import inside
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class VitaminSecretion(Component):
    source = (
        "Assume assembled surface homodimers. Borrow RFVT2 vitamin "
        "scale 0.7 U and 1/T turnover solely as comparison scales. "
        "Assume independent ATP saturation at 1 U."
    )
    pump: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    secreted: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(0.7 * U, within=(0.001, 1000))
    export = cycle(
        rate=turnover * pump * free / (half + free) * atp / (1 * U + atp),
        per_cycle=[move(1, free, secreted), move(1, atp, adp), form(1, pi)], publish_extent=True,
    )


pump = cell.stock(cytosol, "apical_abcg2_dimers", U)
milk = cell.stock(cytosol, "milk_riboflavin", U)
route = VitaminSecretion(pump=pump, free=inside, secreted=milk, atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (
    route,
    synthesis(pump, 0 * U / T, source="Optional mammary membrane delivery."),
    degradation(pump, 0.1 / T, source="Borrow RFVT2 mean residence 10 T."),
)
start: dict[Stock, Quantity] = {pump: 0 * U, milk: 0 * U}
