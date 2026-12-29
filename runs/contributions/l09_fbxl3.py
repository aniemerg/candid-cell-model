"""Optional nuclear CRY1 pulse with SCF-FBXL3 recruitment.

R-HSA-9932535 inferred from mouse. Use phosphoserine (PMIDs 19833968
and 31258021) despite the inconsistent residue name in the event prose.
Track one accessible CRY1 cohort without PER2. Phosphorylation favors
FBXL3 binding. Resolve only this stimulated route and do not extrapolate
to a change in mouse rhythms or to the whole l07_clock CRY family.
Assume SCF can assemble before substrate arrives as observed in vitro.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l09_btrc import PerRecognition
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_kdm2a import ScfAssembly, core
from runs.contributions.l09_spop import nuclear_donor, nuclear_slots
from runs.contributions.l09_turnover import Access, Process
from runs.contributions.l10_ampk import active as ampk
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class CryPriming(Component):
    source = (
        "PMID 19833968. Assume a rapidly exchanging nuclear fraction "
        "of shared active AMPK. Ignore trimer preference. Borrow unit "
        "kinase encounter from l04_ccny with nuclear access included "
        "in the effective coefficient and rapid ATP exchange."
    )
    kinase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(rate=activity * kinase * substrate * atp,
                 per_cycle=[move(1, substrate, primed), move(1, atp, adp)],
                 publish_extent=True)


class CryRecognition(PerRecognition):
    source = (
        "R-HSA-9932535. Borrow l09_btrc one-client recognition, dissociation "
        "and single donor package scales for nuclear SCF-FBXL3. Retain the "
        "phosphate in peptide products. FBXL21 competes in l09_fbxl21."
    )


receptor = cell.stock(nucleus, "free_fbxl3", U)
active = cell.stock(nucleus, "active_scf_fbxl3", U)
client = cell.stock(nucleus, "accessible_cry1", U)
primed = cell.stock(nucleus, "phospho_cry1", U)
bound = cell.stock(nucleus, "scf_fbxl3_phospho_cry1", U)
tagged = cell.stock(nucleus, "tagged_phospho_cry1", U)
occupied = cell.stock(nucleus, "proteasome_cry1", U)
products = cell.stock(nucleus, "cry1_peptide_equivalents", U)
assembly = ScfAssembly(core=core, receptor=receptor, active=active).named("assemble_fbxl3")
mark = CryPriming(kinase=ampk, substrate=client, primed=primed, atp=atp_c, adp=adp_c)
reaction = CryRecognition(ligase=active, client=primed, bound=bound, package=nuclear_donor, tagged=tagged)
parts: tuple[Component, ...] = (
    assembly, mark, reaction,
    Access(pool=active).named("fbxl3_access"), Access(pool=bound).named("bound_cry1_access"),
    synthesis(receptor, 0.05 * U / T, source="Match KDM2A receptor supply."),
    degradation(active, 0.1 / T, source="Borrow KDM2A lifetime while cargo free."),
    Delivery(extracted=tagged, available=nuclear_slots, occupied=occupied).named("deliver_cry1"),
    Process(bound=occupied, free=nuclear_slots, products=products).named("process_cry1"),
)
# At fixed nuclear core compare beta-catenin disposal with and without CRY1.
# Include bound in both SCF and CRY1 totals and occupied in slot and CRY1 totals.
start: dict[Stock, Quantity] = {
    receptor: 0.5 * U, active: 0 * U, client: 0 * U, primed: 0 * U, bound: 0 * U,
    tagged: 0 * U, occupied: 0 * U, products: 0 * U,
}
