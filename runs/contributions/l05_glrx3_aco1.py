"""O76003 GLRX3. Its cluster flux decides whether ACO1 is an RNA
binder or an aconitase.

Cofactor: the two [2Fe-2S] clusters on the GLRX3:BOLA2 donor of
l12_bola2. PMID 26613676 and PMID 27519415 support that donor and its
transfer to CIAPIN1, already modeled, and l03_cia_coupling turns it
into deliverable cytosolic [4Fe-4S]. The missing consumer is ACO1.
PMID 23615448 (Haunhorst et al., Mol Biol Cell 2013, human cells and
zebrafish): GLRX3 depletion lowers cytosolic Fe-S enzyme activity
including aconitase and gives an iron-starvation response, as
expected when IRP1 stays apo. Stehling et al., Cell Metab 2013 (human
cells) show that CIA2A, here CIAO2A, is the targeting factor
specific to IRP1 maturation.

Step added: one deliverable [4Fe-4S] converts one apo ACO1 of
l04_tfrc_ire into holo ACO1 of l10_idh1, with free CIAO2A of
l06_ireb2 read and retained. Consumers: less apo ACO1 for the TFRC,
FTH1 and ALAS2 messages, more aconitase for cytosolic isocitrate and
IDH1, and competition with CDKAL1 for the same clusters. With
CIAPIN1 message, apo ACO1 and CIAO2A supplied, vary the GLRX3:BOLA2
donor and compare IRP1-held TFRC message and isocitrate. ACO1 is
conserved over apo + message-bound + holo + losses. One cluster per
enzyme, none returned.

Assumed: 1/(U² T) at unit factor, apo enzyme and cluster. CIAO1 and
the handoff from the scaffold are absorbed. Cluster loss from holo
ACO1 under oxidants or iron shortage is not modeled, so the switch
runs one way and holo enzyme leaves by its existing first-order loss.
The PKC binding annotation is electronic only and is not used.
Hepatocyte GLRX3 total 2.4e5 copies per cell (PMID 35579278, EV2
Tab3 row 2699) is of record and does not set U. Illustrative, not a
prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l04_tfrc_ire import apo
from runs.contributions.l05_cdkal1 import donor as clusters
from runs.contributions.l06_ireb2 import protector as ciao2a
from runs.contributions.l10_idh1 import aco1 as holo


class Aco1Maturation(Component):
    source = (
        "PMID 23615448 and Stehling et al. 2013. Targeting factor read "
        "and retained. Assumed unit-input rate, linear in the dilute "
        "regime. One [4Fe-4S] per ACO1."
    )
    factor: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    cluster: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    insertion = parameter(1 / (U * U * T), nonnegative=True)
    mature = cycle(
        rate=insertion * factor * apo * cluster,
        per_cycle=[spend(1, apo), spend(1, cluster), form(1, holo)],
        publish_extent=True,
    )


parts: tuple[Component, ...] = (
    Aco1Maturation(factor=ciao2a, apo=apo, cluster=clusters, holo=holo).named("l05_aco1_cluster_insertion"),
)
# No new stock. Apo ACO1, clusters and CIAO2A keep their owners' amounts.
start: dict[Stock, Quantity] = {}
