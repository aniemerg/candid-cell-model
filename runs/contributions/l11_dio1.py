"""Optional DIO1 pulse linking outer-ring removal to nuclear T3 capture.

Compare THRA occupancy and reverse T3 with fixed T4 and thioredoxin.
Count four iodines in T4 and its conjugate, three in reverse T3 and
T3 including receptor-bound forms, two in T2 and one per free iodide.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l01_dio3 import t4, rt3
from runs.contributions.l05_txnrd1 import reduced, oxidized
from runs.contributions.l08_cln7 import iodide
from runs.contributions.l10_thra import t3
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class OuterRingRemoval(Component):
    source = (
        "P49895 reverse RHEA:19745. Human DIO1 apparent Km for T4 "
        "10 micromolar (PMID 32718224), reverse T3 0.59 micromolar "
        "(PMID 18339710). Assume 1 micromolar/U accessible substrate, "
        "common site and equal 1/T turnover at unit thioredoxin. Borrow "
        "DIO3 cytosolic reductant assumption. Budget three unit T4 "
        "hazards including UGT. Assume net nuclear entry in 1 T and "
        "omit onward T3 turnover over this pulse. Buffer protons."
    )
    enzyme: Stock = reads_amount(U)
    hormone: Stock = reads_amount(U)
    reverse: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    iodine: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    entry = parameter(1 / T, nonnegative=True)
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(hormone, capacity=ceiling * hormone, grant=proportional)
    _t4 = hormone / (10 * U)
    _rt3 = reverse / (0.59 * U)
    _flux = activity * enzyme * donor / (1 + _t4 + _rt3)
    activate = cycle(rate=_flux * _t4, per_cycle=[move(1, hormone, product),
                     move(1, donor, spent), form(1, iodine)], publish_extent=True)
    clear = cycle(rate=_flux * _rt3, per_cycle=[move(1, reverse, inactive),
                  move(1, donor, spent), form(1, iodine)], publish_extent=True)
    deliver = flow(source=product, target=nuclear, rate=entry * product, publish_total=True)


enzyme = cell.stock(cytosol, "active_dio1_dimer", U)
product = cell.stock(cytosol, "triiodothyronine", U)
inactive = cell.stock(cytosol, "t2_33prime_diiodothyronine", U)
route = OuterRingRemoval(enzyme=enzyme, hormone=t4, reverse=rt3, product=product,
                         inactive=inactive, donor=reduced, spent=oxidized, iodine=iodide, nuclear=t3)
supply = synthesis(enzyme, 0 * U / T, source="Optional active DIO1 pulse.")
loss = degradation(enzyme, 0.05 / T, source="Borrow DIO3 illustrative 20 T lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {enzyme: 0 * U, product: 0 * U, inactive: 0 * U}
