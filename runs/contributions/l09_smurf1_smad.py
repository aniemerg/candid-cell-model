"""SMURF1 tags resting SMAD1, SMAD5 and SMAD9 for the proteasome.

Reactome R-HSA-201445 (release 99, BlackBoxEvent, cytosol):
ubiquitin-dependent degradation sets the basal level of the BMP
R-SMADs, with SMURF1 (Q9HCE7) as catalyst. PMID 10458166 (Xenopus
embryos and cultured mammalian cells): Smurf1 binds Smad1 and Smad5
and triggers their ubiquitination and proteasomal loss without BMP
receptor activation. SMAD9 follows Reactome's set and is an
assumption. No rate is reported.

The cell holds receptor-dependent loss of the phosphorylated nuclear
trimers in l09_smad_ube2d. The unphosphorylated cytosolic pools of
l03_acvr2a, l09_smad5 and l08_ranbp3l had no loss at all. Add it:
the active SMURF1 of l09_smurf1 docks one resting R-SMAD, reversibly,
spends one cytosolic donor package, and leaves. The tagged chain
takes a shared cytosolic proteasome slot and ends as peptide
equivalents. Chain length is pooled in the one package.

Reuse is everything else the resting pools do: receptor kinases mark
them, and the PPM1A and envelope resets return them after a round of
signaling. Each chain SMURF1 takes is gone from that cycle, so ALK2,
ALK3, ALK6 and ALK1 see less substrate and nuclear SMAD4 trimers
fall at equal ligand. Released partners are SMURF1 at transfer and
the slot at completion. SMURF1 is shared with RUNX2, RHOA and the
SMAD7:TGFBR1 route. The resting cohorts are closed, with no
Translation or supply, so this lowers a pulse and cannot yet hold a
basal level. Silent without SMURF1 and a resting R-SMAD cohort.

Compare phospho-SMAD1, SMAD5 and SMAD9 and their nuclear trimers at
equal BMP input across SMURF1 supply, and RUNX2 tagging across
R-SMAD input. Count each R-SMAD in the docked, tagged, busy and
peptide stocks. Implemented without execution.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_acvr2a import smad1
from runs.contributions.l08_ranbp3l import nine_free
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import Recognition, donor
from runs.contributions.l09_smad5 import resting as smad5
from runs.contributions.l09_smurf1 import active as smurf1
from runs.contributions.l09_turnover import Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RestingSmadSelection(Recognition):
    source = (
        "R-HSA-201445, PMID 10458166. Assumed, the l09_fem1a values: "
        "1/(U T) docking, 0.5/T escape and 1/(U T) transfer at unit "
        "donor, equal for the three R-SMADs. One SMURF1 per docked "
        "chain, protected until release."
    )


class RestingSmadDelivery(Delivery):
    source = (
        "Assumed. Borrow the shared 0.5/(U T) encounter between "
        "tagged cargo and free cytosolic proteasome slots."
    )


class RestingSmadLoss(Process):
    source = (
        "PMID 10458166, proteasomal loss. Borrow the 0.75/T "
        "completion of l09_turnover. Peptides in parent equivalents."
    )


steps: list[Component] = []
start: dict[Stock, Quantity] = {}
for key, client in (("smad1", smad1), ("smad5", smad5), ("smad9", nine_free)):
    held, tagged, busy, products = states = tuple(cell.stock(cytosol, name, U) for name in (
        "smurf1_resting_" + key, "tagged_resting_" + key,
        "proteasome_resting_" + key, "resting_" + key + "_peptide_equivalents",
    ))
    start.update(dict.fromkeys(states, 0 * U))
    steps.extend((
        RestingSmadSelection(free=smurf1, client=client, complexed=held, donor=donor,
                             tagged=tagged).named("l09_smurf1_resting_" + key),
        RestingSmadDelivery(extracted=tagged, available=free,
                            occupied=busy).named("l09_deliver_resting_" + key),
        RestingSmadLoss(bound=busy, free=free, products=products).named("l09_process_resting_" + key),
    ))
# Resting SMAD1 and SMAD5 keep the policies their kinases publish through
# SmadActivation, SMAD9 the one in l07_alk6_smad9, SMURF1 the one in l09_smurf1.
parts: tuple[Component, ...] = tuple(steps)
