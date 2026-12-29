"""RNF103 on the cytosolic face of the ER.

O00237. PMID 18675248 reports ER localization, RING-dependent
ubiquitination of endogenous proteins and interaction with Derlin-1
and VCP in HEK293 cells. No named client assigned. Supply a distinct
pulse of compatible membrane clients at Derlin sites. Delivery to
proteasomes through UFD1/NPL4 is an assumption for this cohort.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_erad import extracted
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_membralin import ExtractionQueue
from runs.contributions.l09_spop import Tagging
from runs.contributions.l09_vcp import motor
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation

active = cell.stock(cytosol, "er_active_rnf103", U)
client = cell.stock(cytosol, "er_rnf103_eligible_clients", U)
tagged = cell.stock(cytosol, "er_rnf103_tagged_clients", U)
engaged = cell.stock(cytosol, "vcp_rnf103_clients", U)
# Borrow one donor package and 1 T tagging at unit inputs from TMUB2.
# Each engaged client reserves one motor. Use the same ATP budget.
tag = Tagging(ligase=active, donor=donor, client=client, tagged=tagged).named("tag_rnf103_clients")
queue = ExtractionQueue(available=motor, tagged=tagged, engaged=engaged, extracted=extracted,
                        atp=atp_c, adp=adp_c).named("extract_rnf103_clients")
parts: tuple[Component, ...] = (
    tag, queue,
    synthesis(active, 0.05 * U / T, source="Match assumed delivery of RNF185 complexes."),
    degradation(active, 0.1 / T, source="Borrow 10 T RNF185 lifetime."),
)
# Compare TMUB2 extraction. Count released material jointly with HRD1
# clients in extracted, occupied and peptide stocks after convergence.
start: dict[Stock, Quantity] = {active: 0.5 * U, client: 0 * U, tagged: 0 * U, engaged: 0 * U}
