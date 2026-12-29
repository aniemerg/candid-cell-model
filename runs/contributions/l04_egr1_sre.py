"""Phospho-CREB1 and phospho-SRF load the responsive EGR1 promoter.

Reactome R-HSA-9612514 (release 99, nucleoplasm): p-S133 CREB1 and
p-S103 SRF bind the EGR1 promoter, in NGF-stimulated transcription.
Event references, titles checked and used for direction: Tyan et
al. 2008 (J Neurochem 105:820, PMID 18088355), SGK1 raises zif268
(EGR1) expression through SRF and CREB1. Bonni et al. 1995 (Mol
Cell Neurosci 6:168, PMID 7551568), Ser133-phosphorylated CREB
induces transcription cooperatively. De Cesare et al. 1998 (PNAS
95:12202, PMID 9770464), RSK2 is needed for growth-factor CREB
phosphorylation. David et al. 2005 (FEBS Lett 579:1534, PMID
15733869), SGK can phosphorylate CREB. No rate, occupancy or fold
induction is taken. The cell marks both factors with nuclear RSK.
SGK1 as their kinase is not represented and is unknown, not zero.

Already present. Nuclear RSK marks CREB1 at Ser133 (l06_creb1) and
SRF dimers at Ser103 (l07_srf_s103), each with ATP use. Those forms
so far loaded MITF-M and FOS sites only. l04_egr1_auto owns the
responsive EGR1 promoter cohort, its basal output, EGR1 binding and
NAB masking, and the route from EGR1 RNA to protein exists.

Model. One open EGR1 promoter takes one marked CREB1 and one marked
SRF dimer together and returns both on release. While loaded it
templates EGR1 nuclear RNA at twice the basal weight. Each promoter
is in one state, so a loaded promoter is not EGR1-occupied or
NAB-masked, and a masked one cannot load.

What changes. RSK activity now reaches EGR1: more marked CREB1 and
SRF load more promoters and raise EGR1 RNA, hence TAP export,
translation, mobile EGR1, NAB2 induction and, with delay, NAB
masking that removes open promoters from loading. Loaded promoters
withhold marked CREB1 from CBP and the MITF-M site and marked SRF
dimers from FOS elements, so those outputs fall when the EGR1 cohort
is large. Sum open + loaded + occupied + masked for the promoter.

Assumed. Joint loading in one step with no single-factor states.
The twofold weight is the illustrative value used at other induced
promoters. ELK1 and CBP at this promoter are not separated. The
cohort defaults to zero and both marks need RSK, so the route is
silent by default. No tested behavior is claimed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l04_egr1_auto as own, l06_creb1 as creb, l07_srf_s103 as srf, transcription as tx
from runs.contributions.l04_adarb2 import targets
from runs.contributions.l07_cdh1 import OccupiedCadherin
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class ResponseLoading(Component):
    source = (
        "R-HSA-9612514, PMID 18088355, PMID 7551568. One marked CREB1 and "
        "one marked SRF dimer per open promoter. Assume 1/(U² T) on "
        "accessible promoters, the unit contact scale extended to two "
        "partners, and the usual 2 T residence."
    )
    creb: Stock = reads_amount(U)
    srf: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    load = cycle(
        rate=association * creb * srf * ac.recruitable.of(vacant, opened, closed),
        per_cycle=[spend(1, creb), spend(1, srf), spend(1, vacant), form(1, loaded)],
        publish_extent=True,
    )
    unload = cycle(
        rate=release * loaded,
        per_cycle=[spend(1, loaded), form(1, creb), form(1, srf), form(1, vacant)],
    )


class InducedOutput(OccupiedCadherin):
    source = (
        "PMID 18088355, direction only. Assume twice basal weight per "
        "loaded promoter, the l07_cdh1 value. Product is the nuclear "
        "EGR1 RNA of l04_adarb2."
    )


loaded = cell.stock(nucleus, "egr1_gene_pcreb1_psrf", U)
# The open promoter, marked CREB1 and marked SRF dimers take their one
# policy each with their owners: l04_egr1_auto, l05_creb_mitf and
# l07_srf_s103. Only release draws the loaded state.
parts: tuple[Component, ...] = (
    ResponseLoading(creb=creb.marked, srf=srf.marked, vacant=own.gene, loaded=loaded,
                    opened=ac.opened, closed=ac.closed).named("l04_egr1_sre_loading"),
    InducedOutput(bound=loaded, opened=ac.opened, closed=ac.closed, productive=ac.productive,
                  actb=tx.actb_available, aldh2=tx.aldh2_available,
                  rna=targets["egr1"][0]).named("l04_egr1_sre_output"),
    # Release here and the ternary factor contact of l04_egr1_elk1 both
    # draw the loaded promoter, so its one policy sits here with the owner.
    RemodelerAccess(pool=loaded).named("l04_egr1_sre_loaded_access"),
)
start: dict[Stock, Quantity] = {loaded: 0 * U}
