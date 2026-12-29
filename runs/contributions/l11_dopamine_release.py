"""Docked dopamine-loaded vesicles release their content on a calcium signal.

At matched VMAT1 loading vary calcium, CAPS or ready SNARE sets and
compare stored dopamine, external dopamine offered to DAT uptake and
dopamine receptors, and the amine left for DBH. Count one dopamine in
docked, primed and open vesicles before it appears outside, and those
three membrane states in the dense-core balance. Silent without stored
amine and docked vesicles. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l11_cadps2 as dc
from runs.contributions.l01_adcy5 import ligand
from runs.contributions.l05_granule_ne import GranuleCommitment, NoradrenalineDischarge
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_vmat1 import stored
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DopamineCommitment(GranuleCommitment):
    source = (
        "R-HSA-380869, event references PMID 17891149, PMID 17478680 "
        "and PMID 12519779. The model stores dopamine in the "
        "VMAT1 granule of l11_vmat1 and has no VMAT2 small vesicle "
        "pool, so release borrows the dense-core route used for "
        "noradrenaline and adrenaline. Westerink and Ewing 2008 Acta "
        "Physiol 192:273, PC12 cells release dopamine from dense-core "
        "vesicles by calcium-triggered exocytosis. One standard load "
        "meets one Rab3-docked capacity within 1 T at unit supply, "
        "assumed. Complexin, liprin-alpha and RIM of the event are "
        "folded into CAPS priming and the ready SNARE set. "
        "PMID 35579278 EV2 Table 3 row 5390 estimates 2.22e4 PPFIA1 "
        "copies per hepatocyte, whole cell, not mapped to U."
    )


class DopamineExit(NoradrenalineDischarge):
    source = (
        "Borrow the 2/T discharge after pore opening. Released "
        "dopamine joins the external pool of l01_adcy5, the same one "
        "DAT in l08_rit2 clears, with equal effective volume assumed."
    )


loaded, primed, opened = states = tuple(cell.stock(cytosol, name, U) for name in (
    "docked_dopamine_granules", "primed_dopamine_granules", "open_dopamine_granules"))
parts: tuple[Component, ...] = (
    DopamineCommitment(cargo=stored, docked=dc.docked, loaded=loaded).named("l11b_dopamine_commitment"),
    dc.DenseCoreRelease(docked=loaded, caps=dc.caps, occupied=primed, fused=opened, signal=dc.calcium,
                        ready=dc.ready, cis=dc.cis).named("l11b_dopamine_priming"),
    Access(pool=primed).named("l11b_primed_dopamine_access"),
    DopamineExit(opened=opened, fused=dc.fused, peptide=ligand).named("l11b_dopamine_exit"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
