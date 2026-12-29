"""Compare Cx32 hexamer formation before and after COPII capture.

At fixed Cx32 and Cx26 count COPII use and mixed connexon supply.
Each homomer at any stage represents six GJB1. Permit early assembly
only in a separate high-density comparison via early_rate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l11_copii as coat, l11_exocyst as ex
from runs.contributions.l11_ergic_connexin import beta1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Cx32Assembly(Component):
    source = (
        "R-HSA-190681 PMID 9184217 ER assembly. PMC2675624 supports "
        "post-ER oligomerization at endogenous levels and earlier "
        "assembly at high abundance. Default to post-ER assembly. "
        "For a high-density patch compare 0.5/T ER assembly, borrowing "
        "Cx26 continuous chain recruitment and 2/T access. Assume one "
        "COPII slot per particle and 2 T post-ERGIC transit. Stable "
        "short cohort, no conversion of hepatocyte hours to T."
    )
    early: Stock = reads_amount(U)
    late: Stock = reads_amount(U)
    packed: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    export_access = share(early, capacity=limit * early, grant=proportional)
    mixed_access = share(late, capacity=limit * late, grant=proportional)
    early_rate = parameter(0 / T, nonnegative=True)
    late_rate = parameter(0.5 / T, nonnegative=True)
    transit = parameter(0.5 / T, nonnegative=True)
    er_pack = cycle(rate=early_rate * early / 6,
                    per_cycle=[spend(6, early), form(1, packed)], publish_extent=True)
    ergic_pack = cycle(rate=late_rate * late / 6,
                       per_cycle=[spend(6, late), form(1, assembled)], publish_extent=True)
    dispatch = flow(source=assembled, target=mobile, rate=transit * assembled)


packed, loaded, outbound, assembled, mobile, held, surface = (
    cell.stock(cytosol, stage + "_gjb1_hexamer", U) for stage in (
        "er", "copii_loaded", "golgi_bound", "ergic", "mobile", "held", "surface",
    )
)
route = Cx32Assembly(early=beta1[0], late=beta1[-1], packed=packed, assembled=assembled, mobile=mobile)
parts: tuple[Component, ...] = (
    route,
    coat.Budding(cargo=packed, capacity=coat.free, loaded=loaded,
                 outbound=outbound, arrived=assembled).named("cx32_hexamer_export"),
    ex.Exocyst(mobile=mobile, free=ex.free, bound=held, membrane=surface,
               ready=ex.ready, cis=ex.cis).named("cx32_delivery"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (packed, loaded, outbound, assembled, mobile, held, surface)}
