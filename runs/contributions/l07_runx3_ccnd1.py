"""R-HSA-8951442. RUNX3 withholds beta-catenin from the CCND1 promoter.

Tetsu and McCormick 1999 (PMID 10201372) and Shtutman 1999 (PMID
10318916), both in colon carcinoma cells, make cyclin D1 a target of
beta-catenin through TCF and LEF-1 sites in its promoter. That
binding is already in l07_fos_sumo, as one beta-catenin on a
TAF1-acetylated CCND1 footprint with TCF buffered. It is not built
again here.

The event lists one regulator that the cell lacks. Ito 2008 (PMID
18772112, human colorectal tumours and Runx3 mutant mice) reports a
ternary complex of RUNX3 with beta-catenin and TCF4 that attenuates
Wnt signalling. Reactome reads it as keeping the pair off the CCND1
promoter. No affinity, rate or occupancy is given.

Form that complex from nuclear RUNX3 of l09_runx3, nuclear
beta-catenin of l09_kdm2a and unmodified TCF7L2 of l10_pias4_sumo,
in one concerted reversible step as for SOX17. The complex binds no
promoter. So less beta-catenin loads the CCND1 footprint, less CCND1
reaches eIF4E export and translation in l04_hhex, and less is left
for AXIN2, NKD2, DKK1, TBL sites and LEF1 at MITF. Held TCF7L2 is
lost to TBL sites, SOX17, PIAS4 and TNIK. Held RUNX3 is out of reach
of MDM2 in l09_runx3 until release. LEF1, TCF7L1 and TCF7 as
alternative partners are left out.

The footprint keeps its buffered TCF, so the explicit TCF7L2 drawn
here limits the complex but not the footprint. Only the withdrawal
of beta-catenin reaches CCND1. That mismatch is the older
approximation and is left in place.

Conditional on an intestinal or gastric epithelial nucleus. RUNX3
and TCF7L2 start at zero. Compare matched footprints, beta-catenin
and TCF7L2 with and without RUNX3. Count one RUNX3, one beta-catenin
and one TCF7L2 per complex. No protein supply or loss is added.
Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_kdm2a import client as beta
from runs.contributions.l09_runx3 import client as runx3
from runs.contributions.l10_pias4_sumo import tcf
from runs.nuclear_inventory import cell, nucleus


class RuntCapture(Component):
    source = (
        "PMID 18772112. One RUNX3 per beta-catenin and TCF7L2. Borrow "
        "the l07_sox17 ternary 1/(U² T) association and 2 T dwell. No "
        "commitment to loss. The fixed rate absorbs the order in which "
        "the Runt domain meets the HMG box and beta-catenin."
    )
    runx: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    on = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    capture = cycle(rate=on * runx * beta * factor,
                    per_cycle=[spend(1, runx), spend(1, beta), spend(1, factor), form(1, held)],
                    publish_extent=True)
    escape = cycle(rate=off * held,
                   per_cycle=[spend(1, held), form(1, runx), form(1, beta), form(1, factor)])


held = cell.stock(nucleus, "runx3_ctnnb1_tcf7l2", U)
# Each partner has one policy: beta-catenin in l08_cby1, TCF7L2 through
# l01_tnik, and RUNX3 in its owner's file l09_runx3, added with this
# change because MDM2 and this capture now both draw on it. The complex
# is drawn only by its own release.
parts: tuple[Component, ...] = (
    RuntCapture(runx=runx3, beta=beta, factor=tcf, held=held).named("l07b_runx3_ctnnb1_tcf7l2_capture"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
