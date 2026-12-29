"""Let PPARA and ERRalpha share the ACADM response element.

R-HSA-1989745. Reactome lists positive regulation by the PPARA:RXRA
coactivator complex, citing PMID 19710929 (Wy14643-treated primary
human and mouse hepatocytes). PMID 7971999 (HepG2 cotransfection,
rat hepatic nuclear extracts) mapped PPAR activation of the MCAD
promoter to one nuclear receptor response element. PMC517878 used the
same promoter for ERRalpha with PGC-1alpha, already in l07_acadm.

Assume one receptor at a time on that element. PPARA therefore takes
the vacant l07_acadm locus that ERRalpha and PGC-1alpha also use.
Select free NCOA1 as the one coactivator and pool MED1, NCOA2,
SMARCD3, TBL1X and TBL1XR1 as permissive. Borrow direction only. No
fold change is taken from the hepatocyte profile.

Output joins the existing ACADM message, so translation, import and
tetramer assembly are unchanged and MCAD supply to ETF on octanoyl-CoA
responds. Compare a PPARA pulse at fixed ERRalpha, PGC-1alpha and
sites. Follow PGC-1alpha left for TFAM, NCOA1 left for FABP1 and ME1,
and matrix MCAD. Count one receptor per occupied unit and one NCOA1
only in the coactivated state. Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l07_acadm as target, transcription as tx
from runs.contributions.l04_fabp1_ppara import Coactivation
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l07_cpt1a import CptSite
from runs.contributions.l07_ncoa1 import free as ncoa1
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_ppara import receptor
from runs.nuclear_inventory import cell, nucleus


class AcadmPparaOutput(MNTTemplate):
    source = (
        "PMID 7971999. Borrow MNT productive weight and rapid export per "
        "coactivated element. Decay and translation stay in l07_acadm."
    )


bound = cell.stock(nucleus, "acadm_ppara_rxr", U)
active = cell.stock(nucleus, "acadm_ppara_ncoa1", U)
parts: tuple[Component, ...] = (
    # Match the FABP1 PPRE and coactivator unit encounters of 1 T and 2 T residence.
    CptSite(free=receptor, vacant=target.locus, bound=bound, opened=ac.opened,
            closed=ac.closed).named("l04_acadm_ppara_contact"),
    Access(pool=bound).named("l04_acadm_ppara_access"),
    Coactivation(reader=ncoa1, free=bound, bound=active).named("l04_acadm_coactivate"),
    AcadmPparaOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                     available=active, message=target.message).named("l04_acadm_ppara_output"),
)
start: dict[Stock, Quantity] = {bound: 0 * U, active: 0 * U}
