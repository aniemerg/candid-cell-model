"""GTP-TC10 holds PARD6B with its atypical PKC at the surface.

UPB-P17081-Q9BYG5 (UniProtKB 2026_04, Q9BYG5 SUBUNIT: PARD6B binds the
GTP-bound forms of CDC42, RHOQ and RAC1 and the N-terminal part of
PRKCI and PRKCZ). PMID 11260256 (Noda 2001, Genes Cells; HeLa and
COS-7 cells and binding assays): human PAR6 proteins bind GTP-bound
Rac and Cdc42 directly through the CRIB-like motif and bind atypical
PKC head to head. The two contacts are not exclusive, so a GTPase,
PAR6 and the kinase form one complex, and with active Rac both
relocate to membrane ruffles. That abstract does not name TC10. The
RHOQ contact rests on the UniProt statement, with the adaptor role
borrowed from Rac and Cdc42. PMID 12725730 (Yamanaka 2003, Curr Biol):
Lgl joins PAR-6 and aPKC without PAR-3 and is phosphorylated by aPKC.
PMID 12234671 concerns Par3 splice forms and is not used.

Consequence followed here. Surface RHOQ-GTP of l01_rhoq captures the
mobile PARD6B:PRKCI unit of l06_pard6b. Each held unit is one fewer
GTP-TC10 for exocyst docking of GLUT4 and for the BORG effectors, and
one fewer kinase pair for JAM and PAR3 at junctions. The held kinase
is membrane-placed without PAR3, so it marks unmodified LLGL2 by the
same transfer l06_pard6b uses, which that module's owner resets.

Both proteins are listed as cytoplasmic. The complex is placed where
GTP-TC10 is, at the surface. PARD6B hepatocyte copies (2.16e4, PMID
35579278 EV2 Table 3 row 8780) are whole-cell and set no U here.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_rhoq import active
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l06_pard6b import (
    JunctionalTransfer, adp_c, atp_c, free, partners, phospho_llgl2,
)
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SwitchAdaptorHold(TransContact):
    source = (
        "UniProt Q9BYG5 and PMID 11260256, qualitative. Assumed: one "
        "PARD6B:PRKCI per GTP-TC10, 1/(U T) capture and 2 T residence, "
        "the inherited values. Held TC10 keeps its GTP and is not "
        "reset until released. No hydrolysis or exchange here."
    )


class SurfaceLglTransfer(JunctionalTransfer):
    source = (
        "PMID 12725730 supports Lgl with PAR-6 and aPKC independent of "
        "PAR-3. Activity of the TC10-held kinase is assumed equal to "
        "the junctional 1/(U^2 T) of l06_pard6b, one ATP per mark. "
        "Activation by GTPase binding is not added on top."
    )


held = cell.stock(cytosol, "rhoq_gtp_pard6b_prkci", U)
# RHOQ-GTP, the mobile kinase pair, unmodified LLGL2 and ATP keep the
# policies their modules publish. Held is drawn by one component.
parts: tuple[Component, ...] = (
    SwitchAdaptorHold(receptor=active, sites=partners, occupied=held).named(
        "l12b_rhoq_pard6b_hold"),
    SurfaceLglTransfer(local=held, substrate=free, product=phospho_llgl2, atp=atp_c,
                       adp=adp_c).named("l12b_rhoq_pard6b_llgl2_mark"),
)
# Compare GLUT4 tethering, junctional PARD6B recruitment and LLGL2 marking
# after equal TC10-GTP pulses as the mobile kinase pair varies. Count held
# in the RHOQ total with GTP retained and in the PARD6B:PRKCI total.
start: dict[Stock, Quantity] = {held: 0 * U}
