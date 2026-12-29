"""OPR-Q9NZ94-P78352. An engaged NLGN3 contact retains PSD-95, as an
NLGN1 contact does, so the two compete for it.

The step behind the signed edge is the same PDZ contact
l01_nlgn1_dlg4 rests on: PMID 9278515 (Irie et al. 1997, Science; rat
brain and recombinant domains) shows PSD-95 binding the cytoplasmic
tail of neuroligin through its third PDZ domain, presenting
neuroligins as the link between the postsynaptic scaffold and
presynaptic neurexin. PMID 18923512 is a later synapse-organization
report. NLGN3 carries the same C-terminal PDZ-binding motif, so the
contact is read as shared across the family; that extension is the
assumption here, since the cited work shows it for neuroligin-1.

Coded here: the NRXN2-beta:NLGN3 trans contact of l01_nlgn3 retains
one PSD-95 from the free pool l12_scribble owns, with the retention
class and rates of l06_lrrtm2_dlg4 unchanged, as the NLGN1, LRRTM2
and NGL-1 arms all use. So this contact competes on equal terms with
them, and with NR2B retention in l08_dlg4, ABR, MPP2 and
palmitoylation.

What changes for a partner of PSD-95: every one of those routes sees
less free PSD-95 as NLGN3 contacts form, and a contact carrying
PSD-95 must lose it before parting, so retained NLGN3 contacts last
longer and return less surface NRXN2-beta to the NLGN1 and NLGN2
arms. The NLGN3 contact pool gained a second consumer here, so its
one policy is added in its owner's file.

NLGN3 binds NRXN2-beta about eighteen times more weakly than NLGN1
does in l01_nlgn3, from the SPR ratio that module borrows, so the
competition starts from fewer NLGN3 contacts at equal sites. Off
until contacts are made.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_nlgn1_dlg4 import NeuroliginRetention
from runs.contributions.l01_nlgn3 import bound
from runs.contributions.l12_scribble import dlg4
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


retained = cell.stock(cytosol, "nrxn2_nlgn3_contact_dlg4", U)
parts: tuple[Component, ...] = (
    NeuroliginRetention(contact=bound, scaffold=dlg4,
                        retained=retained).named("l02_nrxn2_nlgn3_dlg4_retention"),
)
# The retained state counts one NRXN2-beta, one NLGN3 site and one
# PSD-95. Vary NLGN3 sites at matched NLGN1 and compare retained
# PSD-95 on each contact and the free pool left for NR2B.
start: dict[Stock, Quantity] = {retained: 0 * U}
