"""Human-GEM MAR07194. Choose renal apical SIT1. USGEB 2009
abstract book p57, human SIT1 plus collectrin in oocytes,
proline K0.5 0.17 ± 0.12 mM with increased capacity. Use 1.7 U
at PAT2 0.1 mM/U. Attribute the capacity change to delivery only,
since the assay does not separate surface amount from turnover.

Compare EPRS1 substrate after a matched filtrate pulse with and
without initial paired cargo. Each proline entry transfers two
Na and one chloride to cytosol. Include PAT2 and the glycine
costs of l07_sit1 in ion balances.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l07_sit1 import surface, outside, chloride_in, chloride_out, pump
from runs.contributions.l08_prot import bath, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ProlineRecovery(Component):
    source = (
        "Assume one collectrin per SIT1 in a finite preassembled delivery "
        "cohort. Count active sites in l07_sit1 after insertion, with "
        "partner retention implicit through surface retirement. Assume "
        "1 T delivery and reserve glycine occupancy first. Match SIT1 "
        "1 U ion scales, 1/T maximum per site and inward drive."
    )
    cargo: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    gly: Stock = reads_amount(U)
    pro: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    co: Stock = reads_amount(U)
    ci: Stock = reads_amount(U)
    delivery = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1.7 * U, within=(0.001, 1000))
    insert = flow(source=cargo, target=active, rate=delivery * cargo, publish_total=True)
    _na = no / (1 * U + no)
    _free = active * (0.985 * U) / (0.985 * U + gly)
    entry = cycle(
        rate=turnover * _free * pro / (half + pro) * _na * _na * co / (1 * U + co),
        per_cycle=[move(1, pro, cyt), move(2, no, ni), move(1, co, ci)], publish_extent=True,
    )


cargo = cell.stock(cytosol, "apical_bound_sit1_collectrin_cargo", U)
route = ProlineRecovery(cargo=cargo, active=surface, gly=outside, pro=bath, cyt=free,
                        no=pump.sodium_out, ni=pump.sodium_in, co=chloride_out, ci=chloride_in)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {cargo: 0 * U}
