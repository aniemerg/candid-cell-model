"""R-HSA-9858647. HINT1, SIN3A and HDAC1 on beta-catenin at CCND1.

Genovese 2012 (PMID 22647378, human melanoma cells) reports HINT1
on chromatin at the beta-catenin sites of the cyclin D1 promoter by
ChIP, mSIN3a and HDAC1 in HINT1 immunoprecipitates, and less cyclin
D1 with more HINT1. No occupancy, order or rate is measured there.

Use the existing beta-catenin footprint of l07_fos_sumo, where TCF
is buffered. So TCF7L1 and TCF7L2 are not separate stocks here. An
unacetylated nuclear HINT1 dimer of l05_hint1_ac docks first, then
one SIN3A set of l07_sin3a, taken to carry its HDAC1. The docked
footprint is closed to c-Fos:c-Jun, so less CCND1 reaches eIF4E
export and translation in l04_hhex. The recruited deacetylase then
removes the one H3 acetyl equivalent of its own footprint. That
returns the site to the plain l09_taf1 state, frees beta-catenin,
HINT1 and the SIN3A set intact, and leaves one acetate. TAF1 must
spend acetyl-CoA again before Sp1, SP3 or beta-catenin can return.

Jung 2020 (PMID 32636443) reports more beta-catenin binding after
SIRT1 deacetylation of K21 and K30. Take the limiting case in which
only the unmarked dimer docks. Marked dimers do not dock here.

Conditional: nuclear HINT1 import is off by default and CCND1
footprints are supplied only in the serum or melanocyte comparison.
Compare matched footprints and beta-catenin with and without nuclear
HINT1. Follow exportable CCND1, plain sites and Sp1 capture.

Count each docked or recruited footprint once in the CCND1 promoter,
nuclear beta-catenin and HINT1 dimers, and each recruited footprint
in SIN3A sets. Total hepatocyte HINT1 (PMID 35579278, EV2 Tab3 row
4490, 1.04e6 copies per cell) is not converted into nuclear dimers.
The SIN3A half-lives of 30.6 and 31.5 h (PMID 29449567, Data 2 row
4366) are not mapped to T. Its one loss stays in l07_sin3a. No new
protein supply or loss. Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l05_hint1_ac as hint, l07_fos_sumo as wnt, l07_sin3a as sin, l09_taf1 as locus
from runs.contributions.l07_chd8 import beta
from runs.contributions.l07_hic1 import acetate
from runs.nuclear_inventory import cell, nucleus


class CyclinCorepression(Component):
    source = (
        "PMID 22647378. All rates assumed or borrowed. One HINT1 dimer "
        "and one SIN3A set per footprint. Borrow the MITF 1/(U T) HINT1 "
        "capture and 2 T residence, and the l07_sin3a 1 T capture at "
        "unit inputs and 2 T residence. Borrow the l07_sin3a erasure "
        "scale, 0.4 x 0.0089 / 0.0077 per T at one local mark, for a "
        "bound enzyme acting on its own site. Water is buffered. The "
        "fixed rates absorb Pontin and Reptin contacts (PMID 16014379) "
        "and the unresolved HDAC1 to HDAC2 share of the set."
    )
    dimer: Stock = reads_amount(U)
    template: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    corepressor: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    acetate: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    exchange = parameter(0.5 / T, nonnegative=True)
    erasure = parameter((0.4 * 0.0089 / 0.0077) / T, nonnegative=True)
    dock = cycle(rate=binding * dimer * template,
                 per_cycle=[move(1, template, docked), spend(1, dimer)], publish_extent=True)
    undock = cycle(rate=off * docked,
                   per_cycle=[move(1, docked, template), form(1, dimer)])
    recruit = cycle(rate=capture * corepressor * docked,
                    per_cycle=[move(1, docked, recruited), spend(1, corepressor)])
    leave = cycle(rate=exchange * recruited,
                  per_cycle=[move(1, recruited, docked), form(1, corepressor)])
    erase = cycle(rate=erasure * recruited,
                  per_cycle=[move(1, recruited, bare), form(1, acetate), form(1, factor),
                             form(1, dimer), form(1, corepressor)], publish_extent=True)


docked = cell.stock(nucleus, "ccnd1_h3ac_ctnnb1_hint1", U)
recruited = cell.stock(nucleus, "ccnd1_h3ac_ctnnb1_hint1_sin3a_hdac1", U)
# The shared pools drawn here already have one policy each, in their
# owners' files: the footprint in l07_fos_sumo, the nuclear dimer in
# l05_hint1_ac and the SIN3A set through its l07_sin3a docking. Both
# new states are drawn only by this one component. A later user of
# either adds its policy here.
parts: tuple[Component, ...] = (
    CyclinCorepression(
        dimer=hint.chain[0], template=wnt.template, docked=docked, corepressor=sin.complex_free,
        recruited=recruited, bare=locus.plain, factor=beta, acetate=acetate,
    ).named("l07b_hint1_ccnd1_corepression"),
)
start: dict[Stock, Quantity] = {docked: 0 * U, recruited: 0 * U}
