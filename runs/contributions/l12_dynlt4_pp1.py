"""DYNLT4 docking sites limit how much free PP1 is held at the MTOC.

Q5JR98 (UniProtKB 2026_04) DYNLT4 / TCTEX1D4, a Tctex1-type dynein light
chain, enables protein phosphatase 1 binding (GO:0008157, IDA,
PMID:23789093). The source is Korrodi-Gregorio et al., Biol Open 2013;
2(5):453-465, doi:10.1242/bio.20131065 (yeast two-hybrid of a human testis
library, plus co-localization in transfected cells): the PPP1C binding site
lies in a consensus PPP1-binding motif in the DYNLT4 N-terminus, the complex
co-localizes with PPP1 at the microtubule organizing center and along
microtubules, and the motif is required both for complex formation and for
retaining PPP1 at the MTOC. That makes the free N-terminal motif, not the
catalytic subunit, the subunit this module treats as limiting.

What changes over time: unoccupied DYNLT4 motifs, DYNLT4-PPP1C in the
cytosol, and DYNLT4-PPP1C retained at the MTOC. What another component
sees: the shared cytosolic free catalytic pool `released_pp1` owned by
runs.contributions.l09_pp1. Docking removes catalytic subunit from that
pool and release returns it, so the myosin- and membrane-targeting
subunits that draw on the same pool (l02_mypt1, l01_mypt2, l01_mbs85,
l05_timap) assemble less holoenzyme while DYNLT4 holds it. At a fixed SPI
release pulse, compare `mypt1_pp1` and the MYPT1 reset extent with the
DYNLT4 motif supply switched off and at the reference level.

Scope. The same entry places DYNLT4 in the acrosomal vesicle (GO:0001669,
IDA, PMID:23789093) and the paper's physiological reading is sperm
motility and the acrosome reaction. Neither the acrosome nor a germ cell
is represented here, so only the generic cytosolic and MTOC-associated
fraction is modeled, and no sperm phenotype is implied. No substrate is
assigned to the DYNLT4-bound phosphatase: the record supports binding,
localization and retention, not dephosphorylation of a named site, so the
complex retains PPP1C without catalysis rather than inventing a target.
There is no centrosome compartment in the cell, so the retained state is
declared in the cytosol and named for its location.

Implemented and parse-checked only. Not imported, compiled or exercised in
a run, so nothing here is demonstrated behavior.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend,
)
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l09_pp1 import released
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MotifDocking(Component):
    source = (
        "PMID:23789093 establishes an N-terminal consensus PPP1-binding "
        "motif, MTOC and microtubule co-localization, and loss of MTOC "
        "retention when the motif is mutated. It reports no rate constant, "
        "no PPP1C isoform preference and no stoichiometry, so one free "
        "motif binds one catalytic subunit here as the limiting case; "
        "Tctex1-type light chains are obligate homodimers (DYNLT1 "
        "structure, Mok et al. JBC 2001 276:14067), which would allow two "
        "motifs per dimer, so the motif pool is counted in sites rather "
        "than in dimers and that factor is absorbed by the supply rate. "
        "Encounter borrowed at 1/(U T) from the other PP1 targeting "
        "subunits in this cell (l02_mypt1, l05_timap). Cytosolic residence "
        "assumed at 1 T, shorter than the 2 T borrowed for MYPT1, because "
        "only the single N-terminal motif contact is documented and no "
        "second anchoring interface is shown. MTOC residence assumed at "
        "4 T, longer than the cytosolic state, which is what 'retains PPP1 "
        "at the MTOC' asserts in qualitative terms. Movement to the MTOC "
        "is conditional on microtubule polymer being present, since the "
        "paper's retention is along microtubules; the polymer is read, not "
        "consumed, and in the default scenario it is zero, so the retained "
        "state stays empty until a tubulin pulse supplies track. All four "
        "rates are assumed or borrowed, none measured, and all are "
        "replaceable. Motif count is conserved across site, docked and "
        "retained; catalytic count across catalytic, docked and retained."
    )
    site: Stock = reads_amount(U)
    catalytic: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    transport = parameter(0.5 / T, nonnegative=True)
    escape = parameter(0.25 / T, nonnegative=True)
    dock = cycle(
        rate=association * site * catalytic,
        per_cycle=[spend(1, site), move(1, catalytic, docked)], publish_extent=True,
    )
    undock = cycle(
        rate=off * docked,
        per_cycle=[move(1, docked, catalytic), form(1, site)],
    )
    # Retention is motif dependent and track dependent. Divide by a unit
    # amount, not by the polymer pool, so an empty cell gives no transport
    # rather than an undefined one.
    retain = cycle(
        rate=transport * docked * track / (1 * U),
        per_cycle=[move(1, docked, retained)], publish_extent=True,
    )
    leave = cycle(
        rate=escape * retained,
        per_cycle=[move(1, retained, catalytic), form(1, site)],
    )


site = cell.stock(cytosol, "dynlt4_free_ppp1_motif", U)
docked = cell.stock(cytosol, "dynlt4_ppp1c_cytosolic", U)
retained = cell.stock(cytosol, "dynlt4_ppp1c_mtoc", U)
# DYNLT4 has no transcript or Translation in this cell, so an effective
# supply stands in for transcription, translation and dimer assembly, and a
# first-order loss for retirement of the unoccupied cohort. Motifs inside a
# complex are outside that loss path, which makes docking protective; that
# is a simplification, not a measured stabilization. The 4 T lifetime and
# the matched 1 U reference follow runs.methylation so a supply pause is
# visible within one observation window. Hepatocyte abundance and half-life
# tables in shared-cell/evidence do not list DYNLT4, so this is assumed.
motif_supply = synthesis(
    site, 0.25 * U / T,
    source="Assumed effective supply of docking-competent cytosolic DYNLT4 motifs.",
)
motif_loss = degradation(
    site, 0.25 / T,
    source="Assumed first-order loss of unoccupied DYNLT4. The 4 T lifetime is not a measurement.",
)
targeting = MotifDocking(site=site, catalytic=released, docked=docked, retained=retained,
                         track=polymer).named("l12_dynlt4_ppp1_motif_docking")
# Docking and the first-order loss both draw on the motif pool, so it gets
# the one proportional allocation policy, declared here with the stock.
# `released_pp1` and `microtubule_dimers` already carry their owners'
# policies and get none here.
parts: tuple[Component, ...] = (
    motif_supply, motif_loss, targeting,
    Access(pool=site).named("l12_dynlt4_motif_access"),
)
start: dict[Stock, Quantity] = {site: 1 * U, docked: 0 * U, retained: 0 * U}
