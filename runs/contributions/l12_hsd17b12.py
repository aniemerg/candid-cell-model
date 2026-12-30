"""Q53GQ0 GO:0141040 RHEA:48680 in the reductive direction.
PMC5602410, cellular elongation assays support overlapping HACD1/2
specificity. Use HACD2 as the represented route, with HACD1 contribution
unknown. Follow one long-chain cohort at the cytosolic face of the ER.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ElongationMiddleSteps(Component):
    source = (
        "One NADPH per 3R-hydroxyacyl-CoA and one water lost on dehydration. "
        "Buffer protons and water. Choose matched 1 T conversions at unit "
        "inputs to expose competition for NADPH. No final reduction assumed."
    )
    reductase: Stock = reads_amount(U)
    dehydratase: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    hydroxy: Stock = reads_amount(U)
    enoyl: Stock = reads_amount(U)
    reduction = parameter(1 / (U * U * T), nonnegative=True)
    dehydration = parameter(1 / (U * T), nonnegative=True)
    reduce = cycle(rate=reduction * reductase * keto * reduced,
                   per_cycle=[move(1, keto, hydroxy), move(1, reduced, oxidized)],
                   publish_extent=True)
    dehydrate = flow(source=hydroxy, target=enoyl,
                     rate=dehydration * dehydratase * hydroxy, publish_total=True)


hsd = cell.stock(cytosol, "er_active_hsd17b12", U)
hacd2 = cell.stock(cytosol, "er_active_hacd2", U)
keto = cell.stock(cytosol, "er_3_ketoacyl_coa", U)
hydroxy = cell.stock(cytosol, "er_3r_hydroxyacyl_coa", U)
enoyl = cell.stock(cytosol, "er_trans_2_enoyl_coa", U)
elongation = ElongationMiddleSteps(reductase=hsd, dehydratase=hacd2, reduced=nadph,
                                   oxidized=nadp, keto=keto, hydroxy=hydroxy, enoyl=enoyl)
parts: tuple[Component, ...] = (
    elongation,
    *(p for enzyme in (hsd, hacd2) for p in (
        synthesis(enzyme, 0.1 * U / T, source="Assume steady mature ER supply at 1 U."),
        degradation(enzyme, 0.1 / T, source="Borrow ER PIGG model lifetime 10 T."),
    )),
)
# Add 1 U ketoacyl pulse alongside shared NADPH. Acyl-CoA total conserved.
start: dict[Stock, Quantity] = {hsd: 1 * U, hacd2: 1 * U, keto: 0 * U, hydroxy: 0 * U, enoyl: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_hsd17b12 = measured_lifetime("HSD17B12", hsd)
parts = life_hsd17b12.renew(parts)
start.update(life_hsd17b12.start)
