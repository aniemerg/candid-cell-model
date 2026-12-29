"""ATM marks FBXO46 so that FBXO31 destroys it, closing the feedback loop.

Q6PJ61, PMID 30171069 (Choppara et al. 2018, J Biol Chem, human cultured
cells): FBXO46 is the proteasomal regulator of FBXO31, and after DNA damage
activated ATM phosphorylates FBXO46 at Ser-21 and Ser-67, which leads to its
degradation via FBXO31, so ATM governs both FBXO31 levels and FBXO46
degradation through a negative feedback loop. The GO rows give the
SCF-dependent catabolic process and adaptor activity from that study.

l09_fbxo46 builds SCF-FBXO46 from the shared core of l09_fbxo17 and sends
primed FBXO31 to the proteasome. The return arm was missing. Add it: a
damage-activated ATM cohort puts the two marks on free FBXO46 with two ATP,
FBXO31 from the same primed pool takes a core and becomes a ligase, and that
ligase tags the marked FBXO46 for the shared proteasome.

So the two receptors now compete for one SCF core and for the proteasome,
FBXO31 held in its own ligase is out of reach of SCF-FBXO46, and a damage
pulse lowers FBXO46 and thereby raises FBXO31, which is the loop the paper
describes. The ATM cohort and both receptor pools start at zero, so the
default cell is unchanged.

The ATM here is a separate cohort from the PEX5-accessible one in
l09_atm_pex5, since that one is placed at the peroxisome; the damage sensing
and the dimer-to-monomer activation that produce it are not modeled.
Compare retired FBXO31 and FBXO46 across ATM inputs at equal core supply.
Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l09_btrc import PerRecognition
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fbxo17 import core, ScfAssembly, donor
from runs.contributions.l09_fbxo46 import client as fbxo31, receptor as fbxo46
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DamageMarking(Component):
    source = (
        "PMID 30171069 for the kinase, the two serines and the consequence. "
        "No rate is reported. Borrow the 1/(U² T) transfer at unit kinase "
        "and ATP that l09_atm_pex5 uses for the same kinase, with both "
        "marks placed in one event and two ATP spent, as other paired marks "
        "in this cell do. No phosphatase is named, so the marks persist "
        "until the protein is degraded, which overstates their lifetime."
    )
    kinase: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(rate=activity * kinase * receptor * atp,
                 per_cycle=[move(1, receptor, marked), move(2, atp, adp)], publish_extent=True)


class MarkedReceptorRecognition(PerRecognition):
    source = (
        "PMID 30171069 for the direction. Borrow the PER1 capture, release "
        "and transfer scales that l09_fbxo46 uses for its own client, with "
        "one precharged package per commitment, so the two arms of the loop "
        "run on the same assumed timescale. Whether FBXO31 needs its own "
        "phosphodegron on FBXO46 beyond these two marks is not resolved."
    )


atm, marked, ligase, held, tagged, busy, retired = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "damage_activated_atm", "fbxo46_ps21_ps67", "scf_fbxo31", "scf_fbxo31_p_fbxo46",
        "tagged_p_fbxo46", "proteasome_p_fbxo46", "retired_p_fbxo46",
    )
)
# FBXO46, the primed FBXO31 pool, the SCF core, the packages and the
# proteasome keep their declarations, starting amounts and policies with
# their owners, l09_fbxo46 and l09_fbxo17.
parts: tuple[Component, ...] = (
    DamageMarking(kinase=atm, receptor=fbxo46, marked=marked, atp=atp_c,
                  adp=adp_c).named("l09_atm_marks_fbxo46"),
    ScfAssembly(core=core, receptor=fbxo31, active=ligase).named("l09_assemble_fbxo31"),
    MarkedReceptorRecognition(ligase=ligase, client=marked, bound=held, package=donor,
                              tagged=tagged).named("l09_fbxo31_tags_fbxo46"),
    Delivery(extracted=tagged, available=free, occupied=busy).named("l09_deliver_p_fbxo46"),
    Process(bound=busy, free=free, products=retired).named("l09_process_p_fbxo46"),
    *(Access(pool=s).named("l09_" + label + "_access") for s, label in (
        (marked, "fbxo46_ps21_ps67"), (ligase, "scf_fbxo31"), (held, "scf_fbxo31_fbxo46"),
    )),
    synthesis(atm, 0 * U / T, source="Optional damage-activated ATM pulse."),
    degradation(atm, 0.1 / T, source="Borrow the 10 T active kinase lifetime used in this cell."),
)
# Each marked, held, tagged or proteasome-bound unit counts one FBXO46 with
# its two phosphates, each ligase one FBXO31 and one core, and each held unit
# both receptors together.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
