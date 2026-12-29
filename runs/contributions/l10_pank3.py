"""Pantothenate from SMVT now reaches cytosolic PPCS by either kinase.

Compare PANK2 access and cysteine use at fixed vitamin input across
PANK3 amounts. One precursor committed through both steps transfers
one phosphate from ATP and spends a second ATP as AMP plus PPi.
Cysteine stays in the ligated product before decarboxylation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_naa80 import donor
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
        "and vitamin scales and 1/T turnover per dimer. Human PPCS EC "
        "6.3.2.51 ATP-dependent ligation at 1 U/T for unit stocks. "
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
    ppi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    activity = parameter(1 / (U * U * U * T), nonnegative=True)
    _primed = kinase * atp / (atp + 3.11 * (1 * U + inhibitor))
    activate = cycle(rate=turnover * _primed * vitamin / (0.5 * U + vitamin),
                     per_cycle=[move(1, vitamin, substrate), move(1, atp, adp)], publish_extent=True)
    ligate = cycle(rate=activity * ligase * substrate * cysteine * atp,
                   per_cycle=[move(1, substrate, product), spend(1, cysteine),
                              move(1, atp, amp), form(1, ppi)], publish_extent=True)


pank3 = cell.stock(cytosol, "active_pank3_dimer", U)
ppcs = cell.stock(cytosol, "active_ppcs", U)
product = cell.stock(cytosol, "phosphopantothenoyl_cysteine", U)
route = CoaEntry(kinase=pank3, ligase=ppcs, vitamin=pantothenate, substrate=precursor,
                 cysteine=cysteine, product=product, inhibitor=donor,
                 atp=atp_c, adp=adp_c, amp=amp, ppi=ppi)
parts: tuple[Component, ...] = (
    route, Access(pool=pantothenate).named("pantothenate_access"),
    *(part for enzyme in (pank3, ppcs) for part in (
        synthesis(enzyme, 0.025 * U / T, source="Match initial 0.25 U PANK2 cohort."),
        degradation(enzyme, 0.1 / T, source="Illustrative 10 T mean lifetime."),
    )),
)
start: dict[Stock, Quantity] = {pank3: 0.25 * U, ppcs: 0.25 * U, product: 0 * U}
