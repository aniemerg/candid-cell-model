"""Human-GEM MAR07194. Choose renal apical SIT1. USGEB 2009
abstract book p57, human SIT1 plus collectrin in oocytes,
proline K0.5 0.17 ± 0.12 mM with increased capacity. Use 1.7 U
at PAT2 0.1 mM/U. Attribute the capacity change to delivery only,
since the assay does not separate surface amount from turnover.

MAR06860. doi:10.1152/physrev.00018.2006 reviews mammalian
IMINO uptake. Choose 0.15 mM within the 0.1–0.2 mM range for
hydroxyproline, at the ASCT1 bath scale 1 mM/U. Compare ASCT1
alanine exchange at equal external trans-4-hydroxyproline with
varying proline. Each imino acid costs two Na and one chloride.
Reserve glycine occupancy first as in the proline comparison.

Compare EPRS1 substrate after a matched filtrate pulse with and
without initial paired cargo. Each proline entry transfers two
Na and one chloride to cytosol. Include PAT2 and the glycine
costs of l07_sit1 in ion balances.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l07_sit1 import surface, outside, chloride_in, chloride_out, pump
from runs.contributions.l08_asct1_cys import hyp, hyp_out
from runs.contributions.l09_turnover import Access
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
    hi: Stock = reads_amount(U)
    ho: Stock = reads_amount(U)
    kh = parameter(0.15 * U, within=(0.001, 1000))
    delivery = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1.7 * U, within=(0.001, 1000))
    insert = flow(source=cargo, target=active, rate=delivery * cargo, publish_total=True)
    _na = no / (1 * U + no)
    _free = active * (0.985 * U) / (0.985 * U + gly)
    _available = turnover * _free * _na * _na * co / (1 * U + co) / (1 + pro / half + ho / kh)
    hydroxy_entry = cycle(
        rate=_available * ho / kh,
        per_cycle=[move(1, ho, hi), move(2, no, ni), move(1, co, ci)], publish_extent=True,
    )
    entry = cycle(
        rate=_available * pro / half,
        per_cycle=[move(1, pro, cyt), move(2, no, ni), move(1, co, ci)], publish_extent=True,
    )


cargo = cell.stock(cytosol, "apical_bound_sit1_collectrin_cargo", U)
route = ProlineRecovery(cargo=cargo, active=surface, gly=outside, pro=bath, cyt=free, hi=hyp, ho=hyp_out,
                        no=pump.sodium_out, ni=pump.sodium_in, co=chloride_out, ci=chloride_in)
parts: tuple[Component, ...] = (
    route, Access(pool=hyp_out).named("external_trans_4_hydroxyproline_access"),
)
start: dict[Stock, Quantity] = {cargo: 0 * U}
