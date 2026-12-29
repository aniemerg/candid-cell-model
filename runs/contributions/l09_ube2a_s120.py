"""UPM-P49459. CDK9 phosphorylates UBE2A and speeds H2B ubiquitination.

PMID 22592529 (Shchebet et al. 2012, human cells and in vitro,
abstract read): CDK9 binds and phosphorylates UBE2A and raises its
activity, and CDK9 knockdown lowers UBE2A phosphorylation, H2Bub1 and
PCNA monoubiquitination. PMID 11953320 (Sarcevic et al. 2002, human
RAD6A in vitro, abstract read): CDK1 and CDK2 phosphorylate Ser120
and raise conjugating activity 4-fold, S120D raises it 3-fold.

l09_ube2a has one UBE2A form. Here active CDK9 from l07_cdk9 moves
free UBE2A into a phosphorylated form that loads from the same
nuclear UBA1 thioester, docks on the same PAF-WAC-RNF20 scaffold and
the same free H2B K120, and transfers faster. The product joins the
shared H2BK120ub pool, which SAGA (l07_eny2), USP3 and UBR7 use. At
equal ubiquitin vary CDK9 and compare the two transfer extents. Count
UBE2A as free, charged or bound in both states, with one phosphate on
the new three. PCNA stays with the UBE2B pair of l09_rad18.

The default cell now moves part of free UBE2A into the new form.
Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l07_cdk9 import active_t2b
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_ube2a import (
    RAD6Charging, amp, atp_c, e1, free, ligase, marked, paf, ppi, scaffold, site, ubiquitin, wac,
)
from runs.contributions.l10_exchange import adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class Ser120Switch(Component):
    source = (
        "PMID 22592529 for CDK9, no rate read. Assume 1/(U U T), so the "
        "0.1 U cyclin T2b form of l07_cdk9 marks UBE2A at 0.1/T at unit "
        "ATP, and removal at the same 0.1/T by excess phosphatase. The "
        "cyclin partner used on UBE2A is not established, so T2b stands "
        "for the active kinase. Marking is limited to uncharged UBE2A. "
        "Water and the nuclear share of ATP and phosphate are buffered."
    )
    kinase: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    reset = parameter(0.1 / T, nonnegative=True)
    mark = cycle(rate=activity * kinase * plain * atp,
                 per_cycle=[move(1, plain, marked), move(1, atp, adp)], publish_extent=True)
    erase = cycle(rate=reset * marked, per_cycle=[move(1, marked, plain), form(1, pi)])


class PhosphoH2BTransfer(Component):
    source = (
        "PMID 11953320 measured 4-fold higher conjugation in vitro. "
        "Borrow it as 0.6/T against the assumed 0.15/T of l09_ube2a, "
        "applied to transfer only. Docking keeps the 1/(U U T) scale."
    )
    charged: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    paf: Stock = reads_amount(U)
    wac: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    activity = parameter(0.6 / T, nonnegative=True)
    dock = cycle(rate=capture * charged * scaffold * site,
                 per_cycle=[move(1, charged, bound), spend(1, scaffold), spend(1, site)],
                 publish_extent=True)
    write = cycle(rate=activity * bound,
                  per_cycle=[move(1, bound, free), form(1, marked), form(1, ligase),
                             form(1, paf), form(1, wac)], publish_extent=True)


p_free, p_charged, p_bound = states = tuple(cell.stock(nucleus, name, U) for name in (
    "free_ube2a_ps120", "charged_ube2a_ps120", "paf_wac_rnf20_rnf40_ps120_rad6ub_h2b",
))
parts: tuple[Component, ...] = (
    Ser120Switch(kinase=active_t2b, plain=free, marked=p_free, atp=atp_c, adp=adp_c,
                 pi=phosphate_c).named("l09_cdk9_ube2a_s120"),
    RAD6Charging(e1=e1, free=p_free, charged=p_charged, ub=ubiquitin, atp=atp_c, amp=amp,
                 ppi=ppi).named("l09_charge_ube2a_ps120"),
    PhosphoH2BTransfer(charged=p_charged, free=p_free, scaffold=scaffold, site=site, bound=p_bound,
                       marked=marked, ligase=ligase, paf=paf, wac=wac).named("l09_ube2a_ps120_h2b"),
    Access(pool=p_free).named("l09_ube2a_ps120_access"),
    degradation(p_free, 0.05 / T, source="Borrow the 20 T loss of plain UBE2A in l09_ube2a."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
