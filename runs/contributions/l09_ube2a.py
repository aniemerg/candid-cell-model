"""One H2B-K120 cohort in a productive transcription region.

R03 P49459 IDA 284620 and GO:0000785 ISS 284638. PMC3118980,
reconstituted human RAD6–BRE1 on chromatin, supports transcription-
coupled H2B-K120 monoubiquitination. Track RAD6A only, use productive
Pol II as a proxy for local PAF1 occupancy, and retain modified histones.
K120 is distinct from the K34 site in l09_msl2.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.accessibility import productive
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_uba6 import ubiquitin
from runs.contributions.l10_exchange import atp_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class RAD6Charging(Component):
    source = (
        "PMID 17597759 motivates explicit E1 identity. Assume fast nuclear "
        "access to cytosolic free ubiquitin and ATP. Pool ubiquitin activation "
        "and E2 transfer with rapid UBA1 recycling. Use 1 T mean loading "
        "at unit partners as in l09_uba6. No direct use of E2 donor packages."
    )
    e1: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    ub: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    loading = parameter(1 / (U * U * U * T), nonnegative=True)
    charge = cycle(
        rate=loading * e1 * free * ub * atp,
        per_cycle=[spend(1, free), spend(1, ub), spend(1, atp),
                   form(1, charged), form(1, amp), form(1, ppi)],
        publish_extent=True,
    )


class H2BTransfer(Component):
    source = (
        "PMC3118980. Assume available RNF20–RNF40 transfers one ubiquitin "
        "per eligible H2B and returns UBE2A. Borrow the PRC1.6 0.15/T "
        "per-site hazard at unit partners. No erasure in the short pulse."
    )
    charged: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    pol: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    activity = parameter(0.15 / (U * U * U * T), nonnegative=True)
    write = cycle(
        rate=activity * charged * ligase * pol * site,
        per_cycle=[spend(1, charged), spend(1, site), form(1, marked), form(1, free)],
        publish_extent=True,
    )


e1 = cell.stock(nucleus, "active_uba1", U)
free = cell.stock(nucleus, "free_ube2a", U)
charged = cell.stock(nucleus, "charged_ube2a", U)
ligase = cell.stock(nucleus, "active_rnf20_rnf40", U)
site = cell.stock(nucleus, "free_h2bk120", U)
marked = cell.stock(nucleus, "h2bk120ub", U)
charging = RAD6Charging(e1=e1, free=free, ub=ubiquitin, atp=atp_c, charged=charged, amp=amp, ppi=ppi)
writer = H2BTransfer(charged=charged, free=free, ligase=ligase, pol=productive, site=site, marked=marked)
parts: tuple[Component, ...] = (
    charging, writer, Access(pool=free).named("ube2a_access"),
    *(synthesis(s, 0.05 * U / T, source="Assume steady replacement at unit abundance.")
      for s in (e1, free, ligase)),
    *(degradation(s, 0.05 / T, source="Borrow MSL2 20 T lifetime. Loaded E2 protected.")
      for s in (e1, free, ligase)),
)
# Add a ubiquitin pulse to compare allocation to UBA6 versus UBA1.
start: dict[Stock, Quantity] = {
    e1: 1 * U, free: 1 * U, charged: 0 * U, ligase: 1 * U, site: 1 * U, marked: 0 * U,
}
