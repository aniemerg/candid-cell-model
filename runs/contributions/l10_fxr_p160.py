"""Liganded FXR draws RXRA and a p160 before loading NR0B2 sites.

Reactome R-HSA-5340251 with its preceding R-HSA-5340195, nucleoplasm.
PMID 10334992 and 10334993 identify chenodeoxycholate as the most
effective natural FXR ligand and show ligand-dependent SRC-1 contact.
PMID 11870371 and 11387316 show FXR/RXR transactivation in human
hepatic cells. CDCA stands for the DCA, CDCA, LCA set. DCA and LCA
are weaker alternatives on the same pocket and are left out here.

Optional hepatic context. Supply NR1H4, cytosolic CDCA and a p160
cohort, then compare 0 and 0.5 U NCOA1 or NCOA2 at fixed RXRA, and
0.01 against 0.1 U RXRA at fixed p160. The complex is capped by the
scarcest of liganded receptor, RXRA and p160. With more liganded
receptor than the standing 0.01 U RXRA and a 0.5 U p160 cohort,
RXRA runs out first. With only trace p160 the coactivator does.
Implemented from the equations. No run has exercised either case.

Competing uses. Receptor-held CDCA is withheld from SULT2A1, UGT1A3
and SLC27A5. Complex-held NCOA1 is withheld from ESR1 and from the
PPARA sites of ME1, CPT2 and FABP1. Complex-held unmodified NCOA2
is withheld from AR, SUMO tagging and the PPARA sites of CPT2 and
FADS1. Downstream, loaded sites are the l10_fxr cohort that drives
SHP message, LRH-1 masking and CYP7A1 supply.

Balances. NR1H4 is free, liganded, ready or site bound. Each of the
last three holds one CDCA. Ready and site-bound states hold one RXRA.
Only the ready state holds a p160. Sites are vacant, loaded or SUMO1
marked. A cohort loaded directly into l10_fxr adds its own sites.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions.l06_cdca import cdca
from runs.contributions.l07_ncoa1 import free as ncoa1
from runs.contributions.l07_ncoa2 import states as src2
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_fxr import active as loaded
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class BileAcidOccupancy(Component):
    source = (
        "R-HSA-5340195. PMID 10334993 reports a CDCA midpoint near 4.5 "
        "micromolar for SRC1 peptide recruitment by the human FXR ligand "
        "binding domain, cell free. Reporter midpoints in cells were tens "
        "of micromolar. Measured in vitro and mapped at the 1 micromolar/U "
        "that l05_cdca24 assumes. The assay midpoint includes coactivator "
        "peptide, so its use as a ligand half scale is an approximation. "
        "Assume 1/T release and fast exchange of unconjugated CDCA between "
        "cytosol and nucleoplasm, as l10_nr3c1 does for cortisol."
    )
    receptor: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    liganded: Stock = reads_amount(U)
    half = parameter(4.5 * U, within=(0.001, 1000))
    release = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=release * receptor * ligand / half,
                 per_cycle=[spend(1, receptor), spend(1, ligand), form(1, liganded)])
    leave = cycle(rate=release * liganded,
                  per_cycle=[spend(1, liganded), form(1, receptor), form(1, ligand)])


class P160Assembly(Component):
    source = (
        "R-HSA-5340251. One RXRA and one NCOA1 or NCOA2 per liganded "
        "NR1H4, in one effective step with no binding order assigned. "
        "Assumed 20/(U U T), from 0.05 U heterodimer and 0.5 U LXXLL "
        "half scales at the 0.5/T release borrowed from l07_cpt1a "
        "CptPartner. No FXR-specific affinity was measured for either "
        "contact. Equal constants for both p160s isolate competition."
    )
    liganded: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    coactivator: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    association = parameter(20 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    assemble = cycle(rate=association * liganded * partner * coactivator,
                     per_cycle=[spend(1, liganded), spend(1, partner), spend(1, coactivator),
                                form(1, ready)], publish_extent=True)
    separate = cycle(rate=release * ready,
                     per_cycle=[spend(1, ready), form(1, liganded), form(1, partner),
                                form(1, coactivator)])


class Nr0b2Loading(Component):
    source = (
        "PMID 11870371, 11387316 for IR-1 element activation by FXR/RXR. "
        "Assume a 0.005 U half occupancy of accessible sites at the 0.5/T "
        "release below, giving 100/(U T). Gate by open chromatin as "
        "l04_nkx28 PromoterBinding does. The l10_fxr cohort counts the "
        "heterodimer without a coactivator identity, so return the p160 "
        "on loading. Assume the p160 cycles off once the footprint forms. "
        "Becker et al. 2002, EMBO Rep 3:1188, saw fast exchange of both "
        "GR and GRIP1 at a promoter array, a different receptor. A p160 "
        "held through the footprint would deepen the competition."
    )
    ready: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    coactivator: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    association = parameter(100 / (U * T), nonnegative=True)
    load = cycle(rate=association * ready * ac.recruitable.of(vacant, opened, closed),
                 per_cycle=[spend(1, ready), spend(1, vacant), form(1, loaded),
                            form(1, coactivator)], publish_extent=True)


class Nr0b2Unloading(Component):
    source = (
        "Borrow the 2 T dwell of l07_cpt1a CptSite. The unmarked footprint "
        "leaves as liganded NR1H4 and free RXRA. SUMO1-marked sites stay "
        "occupied through the pulse, as l10_fxr states."
    )
    loaded: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    liganded: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    release = parameter(0.5 / T, nonnegative=True)
    unload = cycle(rate=release * loaded,
                   per_cycle=[spend(1, loaded), form(1, vacant), form(1, liganded),
                              form(1, partner)])


fxr = cell.stock(nucleus, "free_nr1h4", U)
# No free RXRA stock existed. PPARA and RAR modules treat RXR as permissive
# or preassembled. They can import this pool when their result depends on it.
rxra = cell.stock(nucleus, "free_rxra", U)
liganded = cell.stock(nucleus, "nr1h4_cdca", U)
with_ncoa1 = cell.stock(nucleus, "nr1h4_cdca_rxra_ncoa1", U)
with_ncoa2 = cell.stock(nucleus, "nr1h4_cdca_rxra_ncoa2", U)
vacant = cell.stock(nucleus, "nr0b2_fxre_vacant", U)
routes = ((ncoa1, with_ncoa1, "ncoa1"), (src2[0], with_ncoa2, "ncoa2"))
parts: tuple[Component, ...] = (
    synthesis(fxr, 0 * U / T, source="Optional hepatocyte or enterocyte receptor input."),
    degradation(fxr, 0.05 / T, source="Assume a 20 T free lifetime as for NCOA1. Bound forms are protected."),
    synthesis(rxra, 0.0005 * U / T, source="Assumed. Balances loss at the 0.01 U standing pool."),
    degradation(rxra, 0.05 / T, source="Assume a 20 T free lifetime as for p300."),
    BileAcidOccupancy(receptor=fxr, ligand=cdca, liganded=liganded).named("l10_fxr_p160_cdca_occupancy"),
    *(step for factor, held, key in routes for step in (
        P160Assembly(liganded=liganded, partner=rxra, coactivator=factor,
                     ready=held).named(f"l10_fxr_p160_{key}_assembly"),
        Nr0b2Loading(ready=held, vacant=vacant, coactivator=factor, loaded=loaded,
                     opened=ac.opened, closed=ac.closed).named(f"l10_fxr_p160_{key}_loading"),
        Access(pool=held).named(f"l10_fxr_p160_{key}_ready_access"),
    )),
    Nr0b2Unloading(loaded=loaded, vacant=vacant, liganded=liganded,
                   partner=rxra).named("l10_fxr_p160_unloading"),
    Access(pool=fxr).named("l10_fxr_p160_nr1h4_access"),
    Access(pool=rxra).named("l10_fxr_p160_rxra_access"),
    Access(pool=liganded).named("l10_fxr_p160_liganded_access"),
    Access(pool=vacant).named("l10_fxr_p160_fxre_access"),
)
# RXRA is broadly expressed, so keep an assumed 0.01 U standing pool. One
# NR0B2 element set at 0.001 U as for other inducible loci. No receptor,
# ligand or p160 by default, which leaves the module idle.
start: dict[Stock, Quantity] = {
    fxr: 0 * U, rxra: 0.01 * U, liganded: 0 * U, with_ncoa1: 0 * U, with_ncoa2: 0 * U,
    vacant: 0.001 * U,
}
