"""P53804, PMID 20059950. Nuclear disposal of phosphorylated AKT.

Use the existing active T308/S473 AKT1 cohort only. Assume fast nuclear
sampling within a single effective capture rate. Tagged AKT stays
nuclear, outside the cytosolic kinase pool, until proteasome processing.
Competent TTC3 abundance includes upstream activation. This avoids
assuming that every newly delivered TTC3 is immediately licensed.

Compare BRF1 or METTL1 phosphorylation at fixed positive AKT1 input.
Existing generic free AKT retirement remains as background. Include
its losses along with nuclear states when tracking the initial pulse.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l04_brf1_akt import active as akt
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_spop import Tagging, nuclear_donor, nuclear_slots
from runs.contributions.l09_turnover import Access, Process
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class AktCommitment(Tagging):
    source = (
        "Assume one precharged nuclear donor package and one encounter "
        "per commitment. Borrow nuclear SPOP effective tagging including "
        "access to a rapidly exchanging fraction of soluble active AKT1."
    )


active = cell.stock(nucleus, "competent_ttc3", U)
tagged = cell.stock(nucleus, "tagged_phospho_akt1", U)
busy = cell.stock(nucleus, "proteasome_phospho_akt1", U)
products = cell.stock(nucleus, "phospho_akt1_peptide_equivalents", U)
route = AktCommitment(ligase=active, donor=nuclear_donor, client=akt, tagged=tagged)
parts: tuple[Component, ...] = (
    route, Access(pool=akt).named("active_akt1_access"),
    Delivery(extracted=tagged, available=nuclear_slots, occupied=busy).named("deliver_akt1"),
    Process(bound=busy, free=nuclear_slots, products=products).named("process_akt1"),
    synthesis(active, 0 * U / T, source="Optional nuclear active TTC3 pulse only."),
    degradation(active, 0.1 / T, source="Borrow AKT1 synthetic 10 T lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, tagged, busy, products)}
