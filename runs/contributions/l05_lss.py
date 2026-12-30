"""Follow oxidosqualene through the first demethylation of lanosterol.

P48449 GO:0000250 and GO:0098554 put LSS at the cytosolic ER face.
Human CYP51A1 UniProt Q16850, EC 1.14.14.154, motivates three
successive oxidations with loss of formate. Represent the active CYP
and its reductase as paired capacity. Each step costs one NADPH,
with oxygen buffered, protons and water implicit. Track the resulting
C29 intermediate separately from cholesterol. At unit enzyme and
cofactor assume equal 1 T step times to expose possible NADPH demand,
with intermediate competition implicit at low occupancy. Add substrate
as a finite pulse. Count 30 carbons per upstream sterol."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l05_txnrd1 import nadph, nadp


class LanosterolProcessing(Component):
    source = __doc__
    lss: Stock = reads_amount(U)
    cyp: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    lanosterol: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    formate: Stock = reads_amount(U)
    nadph: Stock = reads_amount(U)
    nadp: Stock = reads_amount(U)
    cyclization = parameter(1 / (U * T), nonnegative=True)
    oxidation = parameter(1 / (U * U * T), nonnegative=True)
    cyclize = cycle(
        rate=cyclization * lss * substrate,
        per_cycle=[spend(1, substrate), form(1, lanosterol)], publish_extent=True,
    )
    hydroxylate = cycle(
        rate=oxidation * cyp * lanosterol * nadph,
        per_cycle=[spend(1, lanosterol), spend(1, nadph), form(1, alcohol), form(1, nadp)],
    )
    oxidize = cycle(
        rate=oxidation * cyp * alcohol * nadph,
        per_cycle=[spend(1, alcohol), spend(1, nadph), form(1, aldehyde), form(1, nadp)],
    )
    cleave = cycle(
        rate=oxidation * cyp * aldehyde * nadph,
        per_cycle=[spend(1, aldehyde), spend(1, nadph), form(1, product),
                   form(1, formate), form(1, nadp)], publish_extent=True,
    )


lss = cell.stock(cytosol, "er_lss", U)
cyp = cell.stock(cytosol, "er_cyp51a1_por", U)
substrate = cell.stock(cytosol, "oxidosqualene", U)
lanosterol = cell.stock(cytosol, "lanosterol", U)
alcohol = cell.stock(cytosol, "hydroxymethyl_lanosterol", U)
aldehyde = cell.stock(cytosol, "formyl_lanosterol", U)
product = cell.stock(cytosol, "ff_mas", U)
formate = cell.stock(cytosol, "formate", U)
reaction = LanosterolProcessing(
    lss=lss,
    cyp=cyp,
    substrate=substrate,
    lanosterol=lanosterol,
    alcohol=alcohol,
    aldehyde=aldehyde,
    product=product,
    formate=formate,
    nadph=nadph,
    nadp=nadp,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (lss, cyp,) for process in (
        synthesis(enzyme, 0.1 * U / T, source="Assume balanced supply at 1 U active enzyme."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    lss: 1 * U,
    cyp: 1 * U,
    substrate: 0 * U,
    lanosterol: 0 * U,
    alcohol: 0 * U,
    aldehyde: 0 * U,
    product: 0 * U,
    formate: 0 * U,
}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_lss = measured_lifetime("LSS", lss)
parts = life_lss.renew(parts)
start.update(life_lss.start)
