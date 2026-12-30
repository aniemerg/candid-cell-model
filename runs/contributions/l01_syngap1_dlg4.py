"""Q96PV0 SYNGAP1 and P78352 DLG4 (PSD-95). The step behind the
reported positive effect is PDZ binding: the SYNGAP1 carboxy terminus
ends in a PDZ ligand that binds the PSD-95 family, so SYNGAP1 holds
PSD-95. What changes for PSD-95's partners is availability. A PSD-95
on SYNGAP1 is not free for NR2B retention (l08_dlg4), neuroligin-1
(l01_nlgn1_dlg4), LRRTM2 (l06_lrrtm2_dlg4), NGL-1 (l12_lrrc4c), ABR
(l01_abr), MPP2 (l12b_mpp2_dlg4) or palmitoylation (l11_zdhhc15).

PMID 9581761 (Kim 1998, Neuron) and PMID 9620694 (Chen 1998, Neuron)
identify SynGAP as a synaptic Ras GTPase-activating protein that
associates with the PSD-95 family through its carboxy-terminal PDZ
ligand, and report it as one of the most abundant proteins of the
postsynaptic density. PMIDs 26356309 and 37207277 are later synaptic
studies. A signed database edge is not used on its own: this file
rests on the PDZ contact of the cited records.

Demonstrated: the PDZ-ligand contact with the PSD-95 family and
SYNGAP1's abundance at the density. Assumed: 1:1 binding and the
rates, which are the l01_nlgn1_dlg4 and l06_lrrtm2_dlg4 values
unchanged, so SYNGAP1 and the adhesion ligands compete for PSD-95 on
equal terms and the split follows their amounts. Because SYNGAP1 is
abundant there, this route is how a run can hold most of the scaffold
and leave the adhesion routes short, which is the point of having it.

Not modeled: the Ras and Rap GTPase-activating activity that gives
SYNGAP1 its name, and the CaMKII phosphorylation that disperses it
from the density. No Ras substrate is wired to it here, so this file
makes no claim about Ras signaling; both are unknowns and not zeros,
and a later file can add the GAP cycle onto the same free pool.
Optional neuronal cohort, empty by default.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l12_scribble import dlg4
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PdzLigandHold(SkaPairing):
    source = (
        "PMID 9581761 and 9620694 give the contact, no affinity. "
        "Assumed 1/(U T) association and 4 T residence, the values "
        "l08_dlg4, l12_lrrc4c, l06_lrrtm2_dlg4 and l01_nlgn1_dlg4 "
        "use for PSD-95 on a PDZ ligand, set at the call below."
    )


# Owned here: free SYNGAP1 and the SYNGAP1:PSD-95 pair. Free PSD-95
# keeps its owner, l12_scribble, and its one policy (the access share
# of PostsynapticRetention in l08_dlg4, bound to that stock), under
# which this hold competes with every other PSD-95 reader.
# SYNGAP1 carries its own policy because the hold competes with its
# loss. The pair has one route out, release.
free = cell.stock(cytosol, "available_syngap1", U)
held = cell.stock(cytosol, "syngap1_dlg4", U)
parts: tuple[Component, ...] = (
    PdzLigandHold(first=free, second=dlg4, pair=held, off=0.25 / T).named("l01_syngap1_holds_dlg4"),
    synthesis(free, 0 * U / T, source=(
        "Optional postsynaptic SYNGAP1 pulse, off by default. No Translation "
        "makes it yet. The density amount is unknown and not zero."
    )),
    degradation(free, 0.05 / T, source=(
        "Assume a 20 T free lifetime. The only loss of SYNGAP1. A SYNGAP1 "
        "holding PSD-95 is protected."
    )),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}

parts = (*parts, *shared_draws(free))
