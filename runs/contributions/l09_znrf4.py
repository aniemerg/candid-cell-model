"""Q8WWF5, PMID 21205830. Nixin-dependent calnexin loss in cells
expressing exogenous ligase motivates an optional ER ZNRF4 cohort.
Assume only unoccupied lectin is susceptible. Supply CDH1 clients or
UGGT1 substrates and compare processing before calnexin depletion.
No inferred effect on unrelated lectins or glycosidase abundance.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_canx import canx
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_spop import Tagging
from runs.contributions.l09_turnover import Process, free
from runs.contributions.l09_vcp import Extraction, motor
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CanxTag(Tagging):
    source = (
        "Use one precharged E2 package per committed client and the "
        "cytosolic tagging scale. Assume access to the cytosolic tail. "
        "Exact ubiquitin sites and chain lengths are unresolved."
    )


class CanxExtraction(Extraction):
    source = (
        "Assume VCP-assisted ER extraction of the intact tagged lectin, "
        "using the l09_vcp unit encounter and pooled ATP cost. No specific "
        "cofactor requirement inferred. Keep independent cargo bookkeeping."
    )


active = cell.stock(cytosol, "er_active_znrf4", U)
tagged = cell.stock(cytosol, "er_tagged_canx", U)
released = cell.stock(cytosol, "extracted_canx", U)
busy = cell.stock(cytosol, "proteasome_canx", U)
products = cell.stock(cytosol, "canx_peptide_equivalents", U)
tag = CanxTag(ligase=active, donor=donor, client=canx, tagged=tagged)
extract = CanxExtraction(motor=motor, attached=tagged, released=released, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    tag, extract,
    Delivery(extracted=released, available=free, occupied=busy).named("deliver_canx"),
    Process(bound=busy, free=free, products=products).named("process_canx"),
    synthesis(active, 0 * U / T, source="Optional active ER ligase pulse."),
    degradation(active, 0.1 / T, source="Borrow l06_canx glucosidase lifetime."),
)
# Count all four downstream states alongside free and client-bound CANX.
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, tagged, released, busy, products)}
