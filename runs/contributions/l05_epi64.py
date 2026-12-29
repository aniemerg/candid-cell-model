"""Q9BXI6 EPI64. PMID 16923811 melanocyte and biochemical Rab27A
assays, PMC2856897 Rab35 GAP panel. Conditional common mobile
cohort accessing both cytosolic membrane faces. Assume competing
1 U midpoints, 1/T turnover from TBC1D10B. No relative activity
inferred from distinct preparations. Restrict to exposed GTP forms.
Compare pigment transport by MLPH and membrane recycling
by RAB35. Each reset releases one phosphate and retains GDP on
the same Rab. No reloading assumed for pigment Rab during the pulse."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import move
from runs.protein_turnover import synthesis, degradation
from runs.contributions.l01_mlph import melanosome, rab
from runs.contributions.l11_tbc1d10b import active, inactive, phosphate_c


class MobileEpi64(Component):
    source = __doc__
    gap: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pigment: Stock = reads_amount(U)
    recycling: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _rate = turnover * gap / (1 * U + pigment + recycling)
    reset27 = cycle(rate=_rate * pigment,
                    per_cycle=[move(1, pigment, spent), form(1, pi)], publish_extent=True)
    reset35 = cycle(rate=_rate * recycling,
                    per_cycle=[move(1, recycling, idle), form(1, pi)], publish_extent=True)


gap = cell.stock(cytosol, "available_tbc1d10a", U)
spent = cell.stock(melanosome, "pigment_rab27a_gdp", U)
reaction = MobileEpi64(
    gap=gap,
    spent=spent,
    pigment=rab,
    recycling=active,
    idle=inactive,
    pi=phosphate_c,
)
parts: tuple[Component, ...] = (reaction, 
    synthesis(gap, 0 * U / T, source="Optional membrane-accessible cohort."),
    degradation(gap, 0.1 / T, source="Borrow TBC1D10B 10 T lifetime."),
)
start: dict[Stock, Quantity] = {
    gap: 0 * U,
    spent: 0 * U,
}
