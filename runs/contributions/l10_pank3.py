"""Pantothenate from SMVT now reaches cytosolic PPCS by either kinase.

Compare PANK2 access and cysteine use at fixed vitamin input across
PANK3 amounts. One precursor committed through both steps transfers
one phosphate from ATP and spends ATP or CTP as AMP or CMP plus PPi.
Cysteine stays in the ligated product before decarboxylation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_naa80 import donor
from runs.contributions.l03_slc25a36 import cmp_c
from runs.contributions.l12_sgpl1 import ctp
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l06_cth import cysteine
from runs.contributions.l06_pank2 import pantothenate, precursor
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CoaEntry(Component):
    source = (
        "Q9H999 RHEA:16373. PMID 20797618 human PANK3 ATP-first "
        "kinetics with acetyl-CoA regulation. Use apparent ATP Km 311 "
        "micromolar at 100 micromolar/U. Keep 175 micromolar from PMID "
        "30927326 separate. Assume rapid ATP binding with PANK2 inhibitor "
        "and vitamin scales and 1/T turnover per dimer. "
        "Mg and protons buffered."
    )
    kinase: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    vitamin: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    cysteine: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ctp: Stock = reads_amount(U)
    cmp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    activity = parameter(1 / T, nonnegative=True)
    _primed = kinase * atp / (atp + 3.11 * (1 * U + inhibitor))
    activate = cycle(rate=turnover * _primed * vitamin / (0.5 * U + vitamin),
                     per_cycle=[move(1, vitamin, substrate), move(1, atp, adp)], publish_extent=True)
    # MAR04723. PMID 19683078 recombinant human PPCS Km in µM
    # (NTP, phosphopantothenate, cysteine) ATP 269/13/14, CTP
    # 265/57/16. Use 100 µM/U, transfer kcat ratio 0.53/0.56
    # from s^-1 to assumed 1/T ATP ceiling. Competitive occupancy
    # and separable saturation approximate the ping-pong mechanism
    # without ATP cooperativity or delayed PPi release.
    _a = atp / (2.69 * U)
    _c = ctp / (2.65 * U)
    _capacity = activity * ligase / (1 + _a + _c)
    _adenyl = _capacity * _a * substrate / (0.13 * U + substrate) * cysteine / (0.14 * U + cysteine)
    _cytidyl = _capacity * _c * substrate / (0.57 * U + substrate) * cysteine / (0.16 * U + cysteine)
    ligate_ctp = cycle(rate=(0.53 / 0.56) * _cytidyl,
                       per_cycle=[move(1, substrate, product), spend(1, cysteine),
                                  move(1, ctp, cmp), form(1, ppi)], publish_extent=True)
    ligate = cycle(rate=_adenyl,
                   per_cycle=[move(1, substrate, product), spend(1, cysteine),
                              move(1, atp, amp), form(1, ppi)], publish_extent=True)


pank3 = cell.stock(cytosol, "active_pank3_dimer", U)
ppcs = cell.stock(cytosol, "active_ppcs", U)
product = cell.stock(cytosol, "phosphopantothenoyl_cysteine", U)
route = CoaEntry(kinase=pank3, ligase=ppcs, vitamin=pantothenate, substrate=precursor,
                 cysteine=cysteine, product=product, inhibitor=donor,
                 atp=atp_c, adp=adp_c, amp=amp, ppi=ppi, ctp=ctp, cmp=cmp_c).named("pank3_coaentry")
parts: tuple[Component, ...] = (
    route, Access(pool=pantothenate).named("pantothenate_access"),
    Access(pool=precursor).named("phosphopantothenate_access"),
    *(part for enzyme in (pank3, ppcs) for part in (
        synthesis(enzyme, 0.025 * U / T, source="Match initial 0.25 U PANK2 cohort."),
        degradation(enzyme, 0.1 / T, source="Illustrative 10 T mean lifetime."),
    )),
)
start: dict[Stock, Quantity] = {pank3: 0.25 * U, ppcs: 0.25 * U, product: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_ppcs = measured_lifetime("PPCS", ppcs)
parts = life_ppcs.renew(parts)
start.update(life_ppcs.start)
