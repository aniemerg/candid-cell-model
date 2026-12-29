"""Human-GEM MAR05070. Select SLC7A5-CD98 and resolve the
obligatory partner missing from simple histidine uniport. PMID
26256001 supports asymmetric histidine antiport in reconstituted
LAT1. doi:10.1038/s41598-020-73757-y Fig 2 with cholesterol gave
0.87 mM internal and 22.6 µM external histidine Km. Use 100 µM/U
as for LAT2. Keep membrane composition fixed.

MAR05586. PMC5523021 Fig 6C, LAT1/4F2hc oocyte apparent
citrulline Km 0.79 ± 0.08 mM. Borrow as the external scale.
Assume the histidine internal/external ratio for citrulline
to preserve zero net exchange at equal substrate ratios. Compare
ASS1 substrate with varying bath histidine and account for one
opposing histidine per citrulline.

MAR05078. Nicklin et al. (2009), PII S0092867408015195,
supports glutamine efflux accompanying leucine entry. Represent
the reverse pair by symmetric exchange at equal substrate ratios.
Compare leucine delivery for cargo completion as competing QARS1
trapping changes. Every paired leucine entry costs one glutamine.

MAR09402. Select LAT1-CD98, borrowing apparent external Kyn
Km 213 µM from mouse CTL radiotracer uptake (PMID 29773791,
Fig 2b) as an illustrative scale only. Assume Phe resembles His
and transfer face asymmetry to both substrates. Compare cytosolic
KYAT1 access and Phe charging under varying external kynurenine.
Each net LAT1 Kyn import exports one Phe, separate from LAT3.

During extracellular leucine loading compare HARS1 charging and
leucine-limited cargo completion at equal SNAT5 input. Count one
histidine released per leucine delivered, with no net Na transport
by LAT1. Omit leucine export against histidine in this initial pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_afmid import kyn
from runs.contributions.l05_phe_delivery import outside as phe_out, phe
from runs.contributions.l08_xct import kyn_out
from runs.contributions.l09_turnover import Access
from runs.contributions.l03_orc1 import citrulline
from runs.contributions.l05_snat1 import glutamine, outside as gln_out
from runs.contributions.l08_snat5 import bath, his
from runs.contributions.l11_lat2 import leucine, outside_leu
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LatOne(Component):
    source = (
        "Assume surface heterodimers, independent face saturation "
        "and 1/T maximal exchange. Use 1 U external leucine midpoint "
        "as a LAT2-like reference and include citrulline and "
        "extracellular histidine competing for the outer site."
    )
    active: Stock = reads_amount(U)
    hi: Stock = reads_amount(U)
    ho: Stock = reads_amount(U)
    li: Stock = reads_amount(U)
    lo: Stock = reads_amount(U)
    ci: Stock = reads_amount(U)
    co: Stock = reads_amount(U)
    qi: Stock = reads_amount(U)
    qo: Stock = reads_amount(U)
    ki: Stock = reads_amount(U)
    ko: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    po: Stock = reads_amount(U)
    kyn_half = parameter(2.13 * U, within=(0.001, 1000))
    _ko = ko / kyn_half
    _ki = ki / kyn_half * (0.226 / 8.7)
    _po = po / (0.226 * U)
    _pi = pi / (8.7 * U)
    # Low effective affinity for glutamine relative to leucine.
    # Assume a tenfold difference on both faces for sensitivity.
    preference = parameter(0.1, nonnegative=True)
    cit_half = parameter(7.9 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    _hi = hi / (8.7 * U)
    _ho = ho / (0.226 * U)
    _ci = ci / cit_half * (0.226 / 8.7)
    _co = co / cit_half
    _lo = lo / (1 * U)
    _li = li / (1 * U) * (0.226 / 8.7)
    _qo = preference * qo / (1 * U)
    _qi = preference * qi / (1 * U) * (0.226 / 8.7)
    _rate = turnover * active / (1 + _hi + _ci + _qi + _li + _ki + _pi) / (1 + _lo + _ho + _co + _qo + _ko + _po)
    kyn_entry = cycle(rate=_rate * _ko * _pi,
                      per_cycle=[move(1, ko, ki), move(1, pi, po)], publish_extent=True)
    kyn_exit = cycle(rate=_rate * _ki * _po,
                     per_cycle=[move(1, ki, ko), move(1, po, pi)], publish_extent=True)
    gln_exit = cycle(rate=_rate * _qi * _lo,
                     per_cycle=[move(1, qi, qo), move(1, lo, li)], publish_extent=True)
    gln_entry = cycle(rate=_rate * _qo * _li,
                      per_cycle=[move(1, qo, qi), move(1, li, lo)], publish_extent=True)
    cit_entry = cycle(rate=_rate * _hi * _co,
                      per_cycle=[move(1, hi, ho), move(1, co, ci)], publish_extent=True)
    cit_exit = cycle(rate=_rate * _ho * _ci,
                     per_cycle=[move(1, ho, hi), move(1, ci, co)], publish_extent=True)
    exchange = cycle(rate=_rate * _hi * _lo,
                     per_cycle=[move(1, hi, ho), move(1, lo, li)], publish_extent=True)


active = cell.stock(cytosol, "surface_slc7a5_cd98", U)
cit_out = cell.stock(cytosol, "outside_citrulline", U)
route = LatOne(active=active, hi=his, ho=bath, li=leucine, lo=outside_leu,
               ci=citrulline, co=cit_out, qi=glutamine, qo=gln_out,
               ki=kyn, ko=kyn_out, pi=phe, po=phe_out)
parts: tuple[Component, ...] = (
    route,
    Access(pool=kyn_out).named("external_kynurenine_access"),
    Access(pool=phe_out).named("external_phenylalanine_access"),
    synthesis(active, 0 * U / T, source="Optional assembled LAT1-CD98 delivery."),
    degradation(active, 0.1 / T, source="Borrow y+LAT2 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, cit_out: 0 * U}
