"""At fixed total SEC16A partition an optional cohort into mobile
and exit-site forms. Compare SEC13 commitment and ER cargo access
at equal cargo with varying cytosolic ERK2. Count mobile, marked,
exit-site and SEC13-bound SEC16A. Each mark costs one ATP and
releases one phosphate on completion or failed recruitment.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l08_sec16b import sec16a
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_dusp7 import active
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ExitRecruitment(Component):
    source = (
        "OmniPath P01133-O15027 PMID 17081983 is stimulus evidence. "
        "Farhan et al. J Cell Biol 2010 ERK2 kinase study "
        "show active ERK2 can phosphorylate Sec16 and link signaling "
        "to ER exit site number. Use one effective mark without site "
        "assignment. Assume it promotes recruitment before rapid local "
        "dephosphorylation, or is erased without productive docking. "
        "Borrow SEC16B 1 T docking and half-rate failure. Hold the "
        "cohort stable over the pulse as for SEC16B. PMID 29449567 "
        "hepatocyte 45.28 and 58.594 h do not set exit-site turnover."
    )
    kinase: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    localized: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    dock = parameter(1 / T, nonnegative=True)
    erase = parameter(0.5 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    choice = share(marked, capacity=limit * marked, grant=proportional)
    prime = cycle(rate=activity * kinase * mobile * atp,
                  per_cycle=[move(1, mobile, marked), move(1, atp, adp)])
    recruit = cycle(rate=dock * marked,
                    per_cycle=[move(1, marked, localized), form(1, pi)], publish_extent=True)
    abort = cycle(rate=erase * marked, per_cycle=[move(1, marked, mobile), form(1, pi)])


mobile = cell.stock(cytosol, "mobile_sec16a", U)
marked = cell.stock(cytosol, "erk_phospho_sec16a", U)
parts: tuple[Component, ...] = (
    ExitRecruitment(kinase=active, mobile=mobile, marked=marked, localized=sec16a,
                    atp=atp_c, adp=adp_c, pi=phosphate_c),
    # ERK marking here and SAR1-dependent docking in l09_sar1a_sec16a both spend this pool.
    Access(pool=mobile).named("mobile_sec16a_access"),
)
start: dict[Stock, Quantity] = {mobile: 0 * U, marked: 0 * U}
