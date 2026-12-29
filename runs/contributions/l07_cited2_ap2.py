"""R-HSA-8864307. CITED2 with p300 holds AP-2alpha on its promoters.

Bamforth 2001 (PMID 11694877, Cited2 null mouse embryos and
fibroblasts) reports that CITED2 interacts with and co-activates
all TFAP2 isoforms, and that TFAP2 transactivation is defective
without it and rescued by it. Braganca 2003 (PMID 12586840, U2-OS
cells, heterozygous mouse fibroblasts, two-hybrid) finds p300,
TFAP2A and endogenous CITED2 in one immunoprecipitate, CITED2 on the
TFAP2 dimerization domain, and p300 and CBP co-activating TFAP2A in
the presence of CITED2. Braganca 2002 (PMID 11744733) adds CITED4.
No affinity, rate or fold is taken.

CITED4 with CBP on the AP-2alpha CDH1 footprint is already in
l04_cited4. Add the CITED2 and p300 arm on the other AP-2alpha
footprints. CITED2 is new to the cell: nuclear, absent by default,
with an optional supply and one loss. It pairs with the free p300
of l07_auts2. A pair docks on an AP-2alpha-occupied element at
TGFA, ESR1 or CGA. The dimer cannot leave while the pair is docked,
and the docked element keeps the same completion share. So
co-activation here is longer occupancy at unchanged weight, the
reading l04_cited4 uses. The acetyltransferase activity that
Braganca 2003 finds necessary is not given a substrate and is
absorbed in that fixed weight.

CITED2 is the partner that limits by default, then p300. Each pair
and each docked element withholds one p300 from the TFF1 cycle,
RARB2, NPPA and the AUTS2 sites. Docked elements hold their dimer
away from the CDH1 footprint and from each other. More TGFA cargo,
unliganded ESR1 and CGA alpha chain follow through the routes those
three modules already feed. Heterodimers and the other TFAP2
isoforms have no stock and are not added.

Conditional on a CITED2 pulse and AP-2alpha. Compare the three
outputs and free p300 at matched AP-2alpha with and without CITED2.
Count one CITED2 and one p300 per pair and per docked element, with
the element's two AP-2alpha. Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import l07_tfap2a_cga as cga, l07_tfap2a_esr1 as esr, l07_tfap2a_tgfa as tgfa
from runs.contributions import transcription as tx
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l07_auts2 import p300
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class CitedTwoContact(NucleosomeContact):
    source = (
        "PMID 12586840, 11694877. One CITED2 per p300 and one pair per "
        "occupied element. Borrow the 1/(U T) capture and 2 T dwell "
        "that l04_cited4 uses for CITED4 and CBP at both contacts."
    )


class RetainedOutput(MNTTemplate):
    source = "Keep the occupied element's l04_mnt completion share while the pair is docked."


cited2 = cell.stock(nucleus, "free_cited2", U)
pair = cell.stock(nucleus, "cited2_ep300", U)
targets = (("tgfa", tgfa.bound, tgfa.message), ("esr1", esr.bound, esr.message),
           ("cga", cga.bound, cga.message))
held = {label: cell.stock(nucleus, label + "_tfap2a_cited2_ep300", U) for label, _, _ in targets}
# p300 has its one policy in l07_auts2. CITED2 and the pair are declared
# here and each has two or more draws, so their policies are here. Each
# AP-2alpha-occupied element is now drawn by dimer release and by this
# dock, so its policy is added in its owner's file. Each docked state is
# drawn only by its own release.
parts: tuple[Component, ...] = (
    synthesis(cited2, 0 * U / T, source="Optional nuclear CITED2 pulse."),
    degradation(cited2, 0.1 / T, source="Assume a 10 T free lifetime. Paired and docked CITED2 is protected."),
    Access(pool=cited2).named("l07b_cited2_access"),
    CitedTwoContact(reader=p300, free=cited2, bound=pair).named("l07b_cited2_ep300_pair"),
    Access(pool=pair).named("l07b_cited2_ep300_access"),
    *(part for label, occupied, message in targets for part in (
        CitedTwoContact(reader=pair, free=occupied, bound=held[label]).named(f"l07b_cited2_{label}_dock"),
        RetainedOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                       available=held[label], message=message).named(f"l07b_cited2_{label}_output"),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (cited2, pair, *held.values())}
