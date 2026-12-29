"""UPM-P51965. ISG15 on UBE2E1 blocks its charging and nuclear import.

PMID 16428300 (Takeuchi et al. 2005, human UbcH6, abstract read):
UBE2E1 forms a thioester with ISG15 on Cys131 and takes a stable ISG15
on Lys136. The modified enzyme formed no detectable thioester with
ubiquitin. PMID 15545318 (Plafker et al. 2004, abstract read): IPO11
imports human UbcH6, UBE2E2 and UbcM2 only with ubiquitin on the
active cysteine. PMID 11788588 (Malakhov et al. 2002, abstract read):
mouse UBP43, the USP18 ortholog, cleaves ISG15 isopeptide conjugates.

l09_ube2e1 starts with enzyme already in the nucleus, and the cell had
no ISG15. Add a cytosolic UBE2E1 cohort that needs the shared UBA1
thioester, then IPO11 and nuclear Ran-GTP, and arrives in the charged
nuclear pool that serves the RING1B-RYBP writer of H2AK119ub. ISG15
holds part of the cohort back in the cytosol. That blocked import is a
deduction from the two findings above, not a measurement.

Give equal cytosolic UBE2E1, IPO11 and ubiquitin with and without ISG15
and compare import and H2AK119ub. Add this pulse in place of an equal
part of nuclear UBE2E1 supply. ISG15 is interferon-induced and has no
basal input here, so the default cell is unchanged. Count UBE2E1 as
free, charged, IPO11-bound or ISG15-modified plus the nuclear states.
Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l05_xpot import ran_gtp
from runs.contributions.l08_ipo11 import DirectImport, receptor, returning
from runs.contributions.l09_per2 import E2Exchange
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_uba1 import enzyme, loaded
from runs.contributions.l09_ube2e1 import charged as nuclear_charged
from runs.contributions.l10_exchange import atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Isg15Cycle(Component):
    source = (
        "ATP to AMP and PPi per ISG15 as for ubiquitin E1 enzymes. UBA7 "
        "(UBE1L) is named as the ISG15 E1 in PMID 16428300. No rate was "
        "read. Assume 1/(U U T) activation, 1/(U T) passage to UBE2E1 "
        "with Cys131 and Lys136 steps lumped and no ligase, and 0.5/(U T) "
        "removal. USP18 action on this conjugate is assumed. Water buffered."
    )
    e1: Stock = reads_amount(U)
    modifier: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    thioester: Stock = reads_amount(U)
    e2: Stock = reads_amount(U)
    blocked: Stock = reads_amount(U)
    protease: Stock = reads_amount(U)
    activation = parameter(1 / (U * U * T), nonnegative=True)
    passage = parameter(1 / (U * T), nonnegative=True)
    removal = parameter(0.5 / (U * T), nonnegative=True)
    activate = cycle(rate=activation * e1 * modifier * atp,
                     per_cycle=[move(1, e1, thioester), spend(1, modifier), move(1, atp, amp), form(1, ppi)],
                     publish_extent=True)
    attach = cycle(rate=passage * thioester * e2,
                   per_cycle=[move(1, thioester, e1), move(1, e2, blocked)], publish_extent=True)
    remove = cycle(rate=removal * protease * blocked,
                   per_cycle=[move(1, blocked, e2), form(1, modifier)], publish_extent=True)


isg15, thioester, idle, charged, bound, blocked = pulse = tuple(
    cell.stock(cytosol, name, U) for name in (
        "free_isg15", "uba7_isg15_thioester", "cytosolic_ube2e1", "cytosolic_ube2e1_ub",
        "ipo11_ube2e1_ub", "ube2e1_k136_isg15",
    )
)
uba7 = cell.stock(cytosol, "active_uba7", U)
usp18 = cell.stock(cytosol, "active_usp18", U)
parts: tuple[Component, ...] = (
    Isg15Cycle(e1=uba7, modifier=isg15, atp=atp_c, amp=amp, ppi=ppi, thioester=thioester,
               e2=idle, blocked=blocked, protease=usp18).named("l09_ube2e1_isgylation"),
    E2Exchange(donor=loaded, acceptor=idle, released=enzyme, loaded=charged).named("l09_charge_cytosolic_ube2e1"),
    DirectImport(receptor=receptor, cargo=charged, bound=bound, ran=ran_gtp,
                 delivered=nuclear_charged, returning=returning).named("l09_ipo11_ube2e1_import"),
    *(Access(pool=s).named("l09_" + name + "_access") for s, name in (
        (isg15, "isg15"), (uba7, "uba7"), (idle, "cytosolic_ube2e1"))),
    synthesis(isg15, 0 * U / T, source="Optional interferon-induced supply. No interferon route exists yet."),
    synthesis(idle, 0 * U / T, source="Optional pulse, as for UBE2E2 in l08_ipo11."),
    *(synthesis(s, 0.05 * U / T, source="Assume balanced supply at 0.5 U.") for s in (uba7, usp18)),
    *(degradation(s, 0.1 / T, source="Assume the 10 T idle lifetime of UBA1 and UBE2E1.")
      for s in (isg15, idle, uba7, usp18)),
)
start: dict[Stock, Quantity] = {**{s: 0 * U for s in pulse}, uba7: 0.5 * U, usp18: 0.5 * U}
