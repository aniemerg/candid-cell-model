"""Human-GEM MAR05996. doi:10.1152/ajprenal.00360.2004 human
renal NaDC3 voltage clamp supports limited availability of divalent
citrate at neutral pH. Use the interstitial reservoir with intestinal
SLC35G1 absent. Keep apical NaDC1 and neuronal NaCT pools separate.
Assume last citrate pKa 6.4 and clamped pH 7.4, giving a divalent
fraction of 1/11 ignoring lower states, metals and activity corrections.

MAR04938. In the renal case let the common external succinate pool
represent interstitial fluid. Compare DIC uptake and ACLY as the
succinate pulse increases. Count three Na per dicarboxylate.
MAR20209 and RHEA:71968 add S-2-hydroxyglutarate uptake.
PMID 18365245, human NaDC3 currents in oocytes, supports glutarate
derivative transport. Assume a fivefold higher midpoint than succinate
for a sensitivity comparison. Keep the cytosolic product separate
from matrix L2HGDH substrate pending a defined mitochondrial route.
MAR20210 and RHEA:71964 add R-2-hydroxyglutarate with three
sodium. doi:10.1007/s00424-008-0489-2 Fig 1 reports inward
sodium-dependent currents for both enantiomers. Use identical
illustrative scales pending calibration. Keep D2HGDH in the
matrix separate. Track each enantiomer in its own two free pools.
Vary this external pulse and compare succinate uptake and DIC flux.
MAR04443. Use PXMP2 for reversible free adipate passage,
borrowing the small-solute, zero-potential limit of l08_pxmp2_ketone
(PMID 19352492). In the renal pulse include interstitial entry via
NaDC3. doi:10.1007/s00424-008-0489-2 Table 1 reports apparent
adipate Km 0.04 mM from human NaDC3 currents. Assume three Na
and the succinate capacity. Compare peroxisomal ACOT product
retained with varying bath input and compare succinate entry.
Count C6 in adipoyl-CoA, local acid, cytosol and bath.

MAR05992. doi:10.1152/ajprenal.00360.2004 supports renal
alpha-ketoglutarate delivery. Borrow the related glutarate
0.04 mM midpoint from doi:10.1007/s00424-008-0489-2. Compare
BBOX1 output and succinate supply as interstitial alpha-ketoglutarate
competes with succinate for uptake. Count three Na per C5 import
and the subsequent CO2 released on BBOX1 conversion to C4.
Compare ACLY and sodium pump demand for equal interstitial pulses
at different available fractions. Each uptake delivers one citrate
and three sodium. Protonation is buffered and voltage fixed inward.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_bbox1 import keto as akg
from runs.contributions.l06_adipoyl import acid as perox_adipate
from runs.contributions.l08_pxmp2 import pore
from runs.contributions.l08_pxmp2_ketone import KetonePore
from runs.contributions.l08_mct1_pair import succ_out, succinate
from runs.contributions.l08_slc35g1 import bath, citrate_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RenalCitrate(Component):
    source = (
        "doi:10.1152/ajpcell.2000.278.5.C1019 human NaDC3 in HRPE "
        "cells, ~20 micromolar succinate Km at assumed 1 mM/U. Assume "
        "competitive binding with 1 U divalent citrate midpoint and "
        "1/T turnover to preserve the dilute citrate slope. Borrow "
        "NaDC1 sodium midpoint 3 U and Hill slope two."
    )
    active: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    so: Stock = reads_amount(U)
    si: Stock = reads_amount(U)
    lo: Stock = reads_amount(U)
    li: Stock = reads_amount(U)
    ro: Stock = reads_amount(U)
    ri: Stock = reads_amount(U)
    ao: Stock = reads_amount(U)
    ai: Stock = reads_amount(U)
    ka = parameter(0.04 * U, within=(0.001, 1000))
    akg_o: Stock = reads_amount(U)
    akg_i: Stock = reads_amount(U)
    akg_half = parameter(0.04 * U, within=(0.001, 1000))
    kr = parameter(0.1 * U, within=(0.001, 1000))
    kl = parameter(0.1 * U, within=(0.001, 1000))
    ks = parameter(0.02 * U, within=(0.001, 1000))
    kc = parameter(1 * U, within=(0.001, 1000))
    fraction = parameter(1 / 11, within=(0, 1))
    turnover = parameter(1 / T, nonnegative=True)
    _capacity = turnover * active * no * no / (9 * U * U + no * no)
    _ready = _capacity / (1 + fraction * bath / kc + so / ks + lo / kl + ro / kr
                        + akg_o / akg_half + ao / ka)
    take_akg = cycle(
        rate=_ready * akg_o / akg_half,
        per_cycle=[move(1, akg_o, akg_i), move(3, no, ni)], publish_extent=True,
    )
    take_adipate = cycle(
        rate=_ready * ao / ka,
        per_cycle=[move(1, ao, ai), move(3, no, ni)], publish_extent=True,
    )
    uptake_d2hg = cycle(
        rate=_ready * ro / kr,
        per_cycle=[move(1, ro, ri), move(3, no, ni)], publish_extent=True,
    )
    uptake_l2hg = cycle(
        rate=_ready * lo / kl,
        per_cycle=[move(1, lo, li), move(3, no, ni)], publish_extent=True,
    )
    uptake_succinate = cycle(
        rate=_ready * so / ks,
        per_cycle=[move(1, so, si), move(3, no, ni)], publish_extent=True,
    )
    uptake = cycle(
        rate=_ready * fraction * bath / kc,
        per_cycle=[move(1, bath, cyt), move(3, no, ni)], publish_extent=True,
    )


active = cell.stock(cytosol, "basolateral_slc13a3", U)
adipate = cell.stock(cytosol, "adipate", U)
adipate_out = cell.stock(cytosol, "outside_adipate", U)
akg_out = cell.stock(cytosol, "outside_alpha_ketoglutarate", U)
d2hg = cell.stock(cytosol, "d_2_hydroxyglutarate", U)
d2hg_out = cell.stock(cytosol, "outside_d_2_hydroxyglutarate", U)
l2hg = cell.stock(cytosol, "l_2_hydroxyglutarate", U)
l2hg_out = cell.stock(cytosol, "outside_l_2_hydroxyglutarate", U)
route = RenalCitrate(active=active, bath=bath, cyt=citrate_c, no=sodium_out, ni=sodium_in,
                      so=succ_out, si=succinate, lo=l2hg_out, li=l2hg, ro=d2hg_out, ri=d2hg,
                      akg_o=akg_out, akg_i=akg,
                      ao=adipate_out, ai=adipate)
parts: tuple[Component, ...] = (
    KetonePore(channel=pore, local=perox_adipate, cyt=adipate).named("pxmp2_adipate"),
    route, Access(pool=bath).named("interstitial_citrate_access"),
    synthesis(active, 0 * U / T, source="Optional basolateral renal delivery."),
    degradation(active, 0.1 / T, source="Borrow NaDC1 10 T lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, l2hg, l2hg_out, d2hg, d2hg_out,
                                                            akg_out, adipate, adipate_out)}
