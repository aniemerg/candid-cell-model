"""R-HSA-1592233, nuclear PPARGC1A Thr263/Ser266/Thr299.

Follow the acetyl-bearing cohort also available to AMPK. Assume
rapid nuclear access for a fraction of activated p38 alpha/beta
and ATP. Resolve a p38-first branch with three ATP per completion.
PMID 18198341 supports combined p38 and GSK3beta dependence of
SCF-FBXW7 recognition. Assume one additional GSK3beta phosphate
completes eligibility. This pulse isolates turnover without assigning
transcriptional output. Retain one acetyl group and four phosphates
in degraded peptide equivalents. Include all stages in PPARGC1A total.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_frat1 import kinase as gsk3
from runs.contributions.l04_ksrp import active as p38
from runs.contributions.l09_b56a import ligase
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_spop import Tagging, nuclear_donor, nuclear_slots
from runs.contributions.l09_turnover import Access, Process
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_pgc1a import acetyl
from runs.nuclear_inventory import cell, nucleus


class CoactivatorLicensing(Component):
    source = (
        "Borrow basal 0.4/T AMPK scale at unit kinase and ATP per "
        "site. Divide by three for the effective serial p38 step. "
        "Rates absorb nuclear residence. Buffer protons."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    triple: Stock = reads_amount(U)
    licensed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(0.4 / (U * U * T), nonnegative=True)
    prime = cycle(rate=activity * first * substrate * atp / 3,
                  per_cycle=[move(1, substrate, triple), move(3, atp, adp)], publish_extent=True)
    finish = cycle(rate=activity * second * triple * atp,
                   per_cycle=[move(1, triple, licensed), move(1, atp, adp)], publish_extent=True)


triple, licensed, tagged, busy, products = (
    cell.stock(nucleus, "acetyl_ppargc1a_" + suffix, U)
    for suffix in ("p38_3p", "fbxw7_4p", "tagged", "proteasome", "peptide_equivalents")
)
parts: tuple[Component, ...] = (
    CoactivatorLicensing(first=p38, second=gsk3, substrate=acetyl, triple=triple,
                         licensed=licensed, atp=atp_c, adp=adp_c),
    Access(pool=acetyl).named("acetyl_ppargc1a_access"),
    Tagging(ligase=ligase, donor=nuclear_donor, client=licensed, tagged=tagged).named("tag_pgc1a"),
    Delivery(extracted=tagged, available=nuclear_slots, occupied=busy).named("deliver_pgc1a"),
    Process(bound=busy, free=nuclear_slots, products=products).named("process_pgc1a"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (triple, licensed, tagged, busy, products)}
