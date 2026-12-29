"""The NOTCH1 coactivator complex on the PLXND1 promoter supplies surface plexin-D1.

Reactome R-HSA-9021451 (release 99, nucleoplasm): the NOTCH1 or
NOTCH3 coactivator complex binds the PLXND1 gene promoter. Rehman
et al. 2016 (PLoS One 11:e0164660, PMID 27749937): canonical,
RBPJ-dependent Notch signaling raises PlexinD1 expression in
primary endothelial cells and in cancer cells, shown by ligands,
active intracellular domains, knockdown, gamma-secretase block,
qPCR and promoter reporters. Only the endothelial finding is
transferred. The abstract reports no promoter occupancy, fold or
rate, so direct binding rests on the Reactome event.

Already present. The NICD1:RBPJ:MAML1 ternary (l05_notch3 by way
of l09_aph1a) already contacts HES1, HEY1, HES5 and the MYC slot.
Surface plexin-D1 binds SEMA3E, tethers SH3BP1 and gates its RAC1
GAP activity (l06_plxnd1), but was a supplied receptor cohort with
no source and no loss.

Model, for an optional endothelial context. One ternary binds one
PLXND1 promoter, 0.001 U and inert without the ternary. The
occupied promoter templates message, which decays and is
translated into vacant surface receptor.

What changes. Receptor number now follows Notch activation. More
vacant plexin-D1 tethers more SH3BP1 and, with SEMA3E, speeds
RAC1-GTP hydrolysis, so less RAC1-GTP reaches CYFIP1. The ternary
held here is withheld from HES1, HEY1, HES5 and MYC, and from CDK8
marking. Count one ternary per occupied promoter and one chain per
receptor unit.

Assumed. The MAML1 ternary stands for the coactivator complex.
NOTCH3 intracellular domain has no nuclear stock and is unknown,
not zero. Translation lumps ER insertion and delivery to the
surface. A made receptor needs a loss: vacant surface receptor
gets one first-order loss, which it lacked. Tethered and occupied
receptor keep none. No tested behavior is claimed.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import l05_notch3 as n, transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l06_plxnd1 import vacant as receptor
from runs.contributions.l07_maml2 import HesContact
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class PlexinNotchContact(HesContact):
    source = (
        "R-HSA-9021451, PMID 27749937. One ternary per promoter. Borrow "
        "the 1/(U T) binding and 2 T residence used at NOTCH3, HES1 and "
        "HEY1. Leaving returns the intact ternary and a vacant promoter."
    )


class PlexinOutput(MNTTemplate):
    source = (
        "PMID 27749937, direction only. Borrow the small l04_mnt Pol II "
        "completion share for the occupied promoter, with rapid export."
    )


site, docked = nuclear_states = tuple(cell.stock(nucleus, key, U) for key in (
    "plxnd1_promoter_vacant", "plxnd1_promoter_nicd1_rbpj_maml1",
))
message, inactive, busy = cytosolic_states = tuple(cell.stock(cytosol, key, U) for key in (
    "plxnd1_message", "plxnd1_inactive_message", "plxnd1_ribosomes",
))
# The ternary has its policy in l05_notch3 and the vacant receptor in
# l06_plxnd1. Only the contact draws the vacant promoter and only
# release draws the occupied one.
parts: tuple[Component, ...] = (
    PlexinNotchContact(scaffold=site, partner=n.complexed, assembled=docked).named("l04_plxnd1_notch_contact"),
    PlexinOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                 available=docked, message=message).named("l04_plxnd1_notch_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l04_plxnd1_message_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy,
                   product=receptor).named("l04_plxnd1_translation"),
    degradation(receptor, 0.05 / T, source=(
        "Assume a 20 T lifetime for vacant surface plexin-D1, absorbing "
        "endocytosis and lysosomal loss. No hours-to-T mapping."
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear_states, *cytosolic_states)}
start[site] = 0.001 * U
