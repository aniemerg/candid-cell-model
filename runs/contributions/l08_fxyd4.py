"""P59646 FXYD4 (CHIF). Aldosterone-induced regulator of epithelial pump cores.

PMID 11483503 (Beguin 2001): CHIF is associated with the Na,K-ATPase
in renal tissue. In Xenopus oocytes it increases the apparent Na
affinity of the pump and decreases the apparent K affinity. PMID
11181413 (Shi 2001, rat): CHIF is an aldosterone-induced gene found
in the basolateral membrane of collecting duct principal cells and
distal colon surface cells. PMID 21228272 (Mishra 2011): purified
FXYD4 associates with recombinant human alpha1 beta1 and protects
its activity against heat and detergent.

The recruited partner is the bare alpha1 beta1 core of the
l08_fxyd3 epithelial cohort. One CHIF takes one core, which FXYD3,
FXYD5 and FXYD7 then cannot occupy. CHIF pumps work at lower
cytosolic Na. Supply follows the aldosterone-bound MR dimers of
l10_nr3c2, the same signal that raises alpha-ENaC delivery there,
so apical Na entry and basolateral Na export rise together after
an aldosterone pulse fed by l08_nr3c2_ligand.

Stabilization of the core by FXYD4 is measured but not coded,
because bare cores have no loss in this cohort. Glucocorticoid
induction is left out.

Compare cytosolic Na, ATP use and FXYD3 occupancy at equal cores
across aldosterone exposure. Total cores add the CHIF form.
Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, external, flow, form, move, parameter, reads_amount
from runs.contributions import l10_nak as nak
from runs.contributions.l08_fxyd3 import core
from runs.contributions.l08_fxyd5 import Fxyd5Contact
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nr3c2 import mr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import Synthesis, degradation


class AldosteroneInducedSupply(Synthesis):
    source = (
        "PMID 11181413 and 11483503, aldosterone-induced in rat kidney "
        "and colon. Transfer the direction to human. Assume half-maximal "
        "delivery at 1 U nuclear aldosterone-MR dimers and a 0.1 U/T "
        "ceiling. The rate absorbs transcription, export, translation "
        "and membrane delivery. The dimers are read and not consumed."
    )
    protein: Stock = reads_amount(U)
    activator: Stock = reads_amount(U)
    rate = parameter(0.1 * U / T, nonnegative=True)
    produce = flow(source=external("implicit_protein_supply"), target=protein,
                   rate=rate * activator / (1 * U + activator), publish_total=True)


class ChifContact(Fxyd5Contact):
    source = (
        "PMID 21228272 spontaneous association with human alpha1 beta1. "
        "One FXYD per core. Borrow the 1/(U T) capture and 2 T "
        "residence used for the other FXYD regulators here."
    )


class ChifPump(Component):
    source = (
        "PMID 11483503, direction measured in oocytes. Sizes assumed: "
        "Na midpoint halved to 1.5 U and K midpoint raised 1.5-fold to "
        "3 U against the l08_fxyd3 bare references, with the bare "
        "0.4/(U T) maximum at unit ATP. Three Na out and two K in per "
        "ATP. Zero voltage, no reverse mode."
    )
    pump: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ki: Stock = reads_amount(U)
    ko: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    k = parameter(0.4 / (U * T), nonnegative=True)
    sodium_half = parameter(1.5 * U, within=(0.001, 1000))
    potassium_half = parameter(3 * U, within=(0.001, 1000))
    _na = ni * ni
    _capacity = pump * _na / (_na + sodium_half * sodium_half) * ko / (ko + potassium_half)
    transport = cycle(rate=k * atp * _capacity,
                      per_cycle=[move(3, ni, no), move(2, ko, ki), move(1, atp, adp), form(1, pi)],
                      publish_extent=True)


free = cell.stock(cytosol, "basolateral_free_fxyd4", U)
bound = cell.stock(cytosol, "atp1a1_atp1b1_fxyd4", U)
supply = AldosteroneInducedSupply(protein=free, activator=mr).named(
    "synthesis_" + free.key.replace(".", "_"))
parts: tuple[Component, ...] = (
    ChifContact(core=core, regulator=free, occupied=bound).named("l08_fxyd4_pump_contact"),
    ChifPump(pump=bound, ni=nak.sodium_in, no=nak.sodium_out, ki=nak.potassium_in,
             ko=nak.potassium_out, atp=nak.atp_c, adp=nak.adp_c,
             pi=nak.phosphate_c).named("l08_fxyd4_pump_transport"),
    Access(pool=free).named("l08_fxyd4_access"),
    supply,
    degradation(free, 0.1 / T, source="Borrow the 10 T residence used for free FXYD5."),
)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
