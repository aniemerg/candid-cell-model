"""UBE2QL1-assisted commitment competes for licensed cyclin E1.

A1L167 UniProtKB 2026_04. PMID 24000165 reports ubiquitin on C88,
FBXW7 association and facilitated CCNE1 turnover in human cell studies.
Direct priming of licensed cyclin by this E2 is a replaceable hypothesis.
Leave the existing E2-independent-of-UBE2QL1 route available. Both routes
require an extension package before entry to the same proteasome cohort.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions import l09_fbxw7 as cyclin, l09_ube2a as rad, l09_spop as nuclear
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class CyclinPriming(Component):
    source = (
        "PMID 24000165. Assume transfer after rapid encounter with "
        "SCF-FBXW7 using l09_spop's unit encounter scale. Retain "
        "the priming ubiquitin in the downstream client cohort."
    )
    charged: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    prime = cycle(
        rate=transfer * charged * ligase * substrate,
        per_cycle=[spend(1, charged), spend(1, substrate), form(1, free), form(1, primed)],
        publish_extent=True,
    )


free = cell.stock(nucleus, "free_ube2ql1", U)
charged = cell.stock(nucleus, "charged_ube2ql1", U)
primed = cell.stock(nucleus, "ube2ql1_primed_ccne1", U)
# Assume UBA1 supplies the thioester, with activation and handoff lumped.
charging = rad.RAD6Charging(e1=rad.e1, free=free, ub=rad.ubiquitin, atp=rad.atp_c,
                             charged=charged, amp=rad.amp, ppi=rad.ppi).named("charge_ube2ql1")
priming = CyclinPriming(charged=charged, free=free, ligase=cyclin.ligase,
                        substrate=cyclin.licensed, primed=primed)
extension = nuclear.Tagging(ligase=cyclin.ligase, donor=nuclear.nuclear_donor,
                            client=primed, tagged=cyclin.tagged).named("extend_ccne1")
parts: tuple[Component, ...] = (
    charging, priming, extension,
    Access(pool=cyclin.licensed).named("licensed_ccne1_access"),
    Access(pool=free).named("ube2ql1_access"),
    synthesis(free, 0.025 * U / T, source="Assume idle replacement as for UBE2D1."),
    degradation(free, 0.1 / T, source="Borrow free UBE2D1 lifetime of 10 T. Loaded E2 protected."),
)
# Count primed with licensed, tagged, occupied and processed cyclin.
start: dict[Stock, Quantity] = {free: 0.25 * U, charged: 0 * U, primed: 0 * U}


# UBE2QL1 (UniProt A1L167, GO:0061631) supplies the nucleus pool read by CyclinPriming.
# Combine folding and nuclear delivery into one effective transit. Count each completed
# chain once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "UBE2QL1", free, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
