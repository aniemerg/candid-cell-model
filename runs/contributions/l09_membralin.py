"""One eligible ER-membrane TMUB2 cohort, indexed from the cytosol.

R03 Q4ZIN3 identifies TMEM259. Human-cell experiments PMC7482433
support endogenous TMUB2 turnover by RNF185–membralin. Use a TMUB1
partner in the active complex and a separate TMUB2 client pulse.
Borrow p97 dependence from the CYP51A1 membrane reporter, explicitly
a hypothesis for this client. Existing CYP51A1 loss remains with l05_lss.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_vcp import motor
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_spop import Tagging
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_turnover import Process, free
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ExtractionQueue(Component):
    source = (
        "PMC7482433. One tagged membrane client reserves one UFD1–NPL4 "
        "motor until release. Borrow l09_vcp's one ATP budget unit and "
        "1 T service scale at 1 U ATP. Assume similar waiting time at "
        "1 U idle motor. Ignore deubiquitination during extraction."
    )
    available: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    extracted: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    recruit = parameter(1 / (U * T), nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    reserve = cycle(rate=recruit * tagged * available,
                    per_cycle=[spend(1, tagged), spend(1, available), form(1, engaged)])
    extract = cycle(rate=activity * engaged * atp,
                    per_cycle=[spend(1, engaged), spend(1, atp), form(1, available),
                               form(1, extracted), form(1, adp)], publish_extent=True)


ligase = cell.stock(cytosol, "er_rnf185_membralin_tmub1", U)
client = cell.stock(cytosol, "eligible_er_tmub2", U)
tagged = cell.stock(cytosol, "tagged_er_tmub2", U)
engaged = cell.stock(cytosol, "vcp_tmub2", U)
extracted = cell.stock(cytosol, "extracted_tmub2", U)
busy = cell.stock(cytosol, "proteasome_tmub2", U)
products = cell.stock(cytosol, "tmub2_peptide_equivalents", U)
queue = ExtractionQueue(available=motor, tagged=tagged, engaged=engaged, extracted=extracted,
                        atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    queue,
    synthesis(ligase, 0.05 * U / T, source="Assume delivery maintaining 0.5 U assembled ligase."),
    degradation(ligase, 0.1 / T, source="Borrow 10 T lifetime from other ligase cohorts."),
    Tagging(ligase=ligase, donor=donor, client=client, tagged=tagged).named("tag_tmub2"),
    Delivery(extracted=extracted, available=free, occupied=busy).named("deliver_tmub2"),
    Process(bound=busy, free=free, products=products).named("process_tmub2"),
)
# Synthetic pulse. Engaged counts toward VCP and TMUB2, busy toward
# proteasome and TMUB2. Compare l09_vcp.attached at fixed starting load.
start: dict[Stock, Quantity] = {
    ligase: 0.5 * U, client: 0.25 * U, tagged: 0 * U, engaged: 0 * U,
    extracted: 0 * U, busy: 0 * U, products: 0 * U,
}
