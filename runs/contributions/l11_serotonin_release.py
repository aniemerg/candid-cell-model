"""Serotonin is stored by granule VMAT1 and released from docked vesicles.

With a cytosolic serotonin pulse and the VMAT1 granule of l11_vmat1
compare serotonin left for MAOA and N-acetylation, stored serotonin,
and external serotonin offered to HTR receptors, SERT and PMAT as
calcium, CAPS or ready SNARE sets vary. Loading shares the granule
proton reserve with catecholamine storage, two protons per amine.
Count one serotonin in stored, docked, primed and open vesicles before
it appears outside. Silent without granule VMAT1 or docked vesicles.
Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l11_cadps2 as dc, l11_vmat1 as granule
from runs.contributions.l01_htr3a import agonist
from runs.contributions.l05_granule_ne import GranuleCommitment, NoradrenalineDischarge
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_maoa import serotonin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SerotoninStorage(granule.MonoamineStorage):
    source = (
        "P54219. Erickson et al. 1996 PNAS 93:5166 human VMAT1 and "
        "VMAT2 both transport serotonin, VMAT1 in endocrine cells. "
        "Borrow the l11_vmat1 catecholamine law, 0.5/(U² T) at unit "
        "transporter and acid with two H+ per amine, dilute in both "
        "substrates so they add without mutual inhibition. The "
        "neuronal VMAT2 small vesicle of the event is not a stock, so "
        "storage and release use the granule, as in enterochromaffin "
        "cells."
    )


class SerotoninCommitment(GranuleCommitment):
    source = (
        "R-HSA-380901 release and R-HSA-380905 docking and priming, "
        "event references PMID 17891149, PMID 17478680, PMID 12519779, "
        "PMID 17989281, PMID 15935055 and PMID 9701566. One standard load meets one Rab3-docked "
        "capacity within 1 T at unit supply, assumed as for "
        "noradrenaline. Complexin, liprin-alpha and RIM of the event "
        "are folded into CAPS priming and the ready SNARE set. "
        "PMID 35579278 EV2 Table 3 row 5390 estimates 2.22e4 PPFIA1 "
        "copies per hepatocyte, whole cell, not mapped to U."
    )


class SerotoninExit(NoradrenalineDischarge):
    source = (
        "Borrow the 2/T discharge after pore opening. Released "
        "serotonin joins the external pool of l01_htr3a with equal "
        "effective volume assumed."
    )


stored, loaded, primed, opened = states = tuple(cell.stock(cytosol, name, U) for name in (
    "granule_serotonin", "docked_serotonin_granules", "primed_serotonin_granules",
    "open_serotonin_granules"))
parts: tuple[Component, ...] = (
    SerotoninStorage(transporter=granule.vmat, cyt=serotonin, stored=stored, acid=granule.acid,
                     displaced=granule.displaced).named("l11b_serotonin_storage"),
    SerotoninCommitment(cargo=stored, docked=dc.docked, loaded=loaded).named("l11b_serotonin_commitment"),
    dc.DenseCoreRelease(docked=loaded, caps=dc.caps, occupied=primed, fused=opened, signal=dc.calcium,
                        ready=dc.ready, cis=dc.cis).named("l11b_serotonin_priming"),
    Access(pool=primed).named("l11b_primed_serotonin_access"),
    SerotoninExit(opened=opened, fused=dc.fused, peptide=agonist).named("l11b_serotonin_exit"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
