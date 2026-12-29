"""R-HSA-381290. NCOR1 holds PPARG:RXRA silent on the glycerol kinase gene.

Guan 2005 (PMID 15681609, adipocytes) reports that PPARgamma
recruits corepressor histone deacetylase complexes to the glycerol
kinase gene, that thiazolidinediones make them leave while
coactivators arrive, and that PGC-1alpha recruitment is enough to
release them. The classic target aP2 is instead constitutively
associated with coactivators. So the corepressor hold is selective
by gene. The event's own references (PMID 17011499, 8970730) are
reviews whose abstracts give no corepressor detail. No rate, fold
or occupancy is taken.

The cell had PPARgamma2:RXRalpha (l04_pparg_rxra) on ELOVL3, ACSL1
and LIPE elements with corepressor exchange left open, and glycerol
kinase (l03_gk) at a fixed effective supply. Add the gene the
source names. The pair binds a supplied glycerol kinase element.
One NCOR1 of l10_ppara then docks on the occupied element and
silences it. Only occupied, undocked elements give message, and
that message scales the one existing glycerol kinase supply up to
twofold. No hold is placed on the other three elements, following
the aP2 result. Whether they resemble aP2 is not known.

NCOR1 is the partner that limits by default: it is an optional pool
that starts empty, so the gene then runs unrepressed whenever the
pair is present. With NCOR1 supplied, each docked element withholds
one NCOR1 from SUMO-PPARalpha masking, SETD5, the LXR hold at ABCA1
and UGT1A3 and the other NCOR1 users, and one pair from ELOVL3,
ACSL1 and LIPE elements for the longer residence. Less glycerol
kinase leaves more LIPE-released glycerol unphosphorylated and
lowers glycerol 3-phosphate return at one ATP each.

Assumed. A pair without corepressor is treated as competent at a
basal weight. Ligand-driven exchange of NCOR1 for p300
(R-HSA-381309) is in l07_fabp4_pparg_gk. PGC-1alpha release is not
resolved, and the fixed 2 T dock residence absorbs it.
l07_pparg_corepressor separately holds the pair with NCOR1 in
solution, off every element. Both holds draw the one NCOR1 pool.
NCOR2 and HDAC3 are listed with NCOR1.
SMRT:HDAC3 exists in l07_pp4 but its use here is not assigned, and
no histone deacetylation is drawn. The 0.001 U element, the
midpoint and the doubling limit are borrowed scales.

Conditional on a PPARgamma2 pulse. At matched pulse vary NCOR1 and
compare induced message, glycerol kinase and glycerol capture.
Count one pair per occupied or docked element and one NCOR1 per
docked element. Glycerol kinase keeps one supply and one loss.
Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs import protein_turnover as pt
from runs.contributions import l03_gk as gk, transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_pparg_rxra import dimer
from runs.contributions.l07_chd6 import NqoSupply
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_ppara import ncor
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class GkPairedSite(InhibitorBinding):
    source = (
        "PMID 15681609 for PPARgamma at the glycerol kinase gene. One "
        "pair per element. Keep the l04_pparg_rxra values, 1/(U T) "
        "entry and 0.5/T escape. Departure returns the intact pair."
    )


class CorepressorDock(NucleosomeContact):
    source = (
        "PMID 15681609. One NCOR1 per occupied element. Borrow the "
        "1/(U T) capture and 2 T residence of PPARalpha masking in "
        "l10_ppara. The pair cannot leave while NCOR1 is docked."
    )


class GkOutput(MNTTemplate):
    source = "Borrow the l04_mnt completion share per occupied, undocked element, with rapid export."


class GkResponse(NqoSupply):
    source = (
        "Borrow the NQO1 0.001 U half-response and doubling limit for "
        "effective glycerol kinase delivery, as l04_lipe_pparg does for LIPE."
    )


site, occupied, held = nuclear = tuple(cell.stock(nucleus, key, U) for key in (
    "gk_pparg_element", "gk_pparg2_rxra", "gk_pparg2_rxra_ncor1",
))
message, inactive = cytosolic = tuple(cell.stock(cytosol, key, U) for key in (
    "gk_pparg_induced_mrna", "gk_pparg_inactive_mrna",
))
supply, = (p for p in gk.parts if isinstance(p, pt.Synthesis) and p.protein.key == gk.active.key)
# The pair and NCOR1 each have one policy with their owners
# (l04_pparg_rxra, l07_setd5). Pair escape and the NCOR1 dock both draw
# the occupied element, so its policy is here. No other control acts on
# the glycerol kinase supply.
parts: tuple[Component, ...] = (
    GkPairedSite(inhibitor=dimer, partner=site, bound=occupied).named("l07b_gk_pparg_site"),
    Access(pool=occupied).named("l07b_gk_pparg_occupied_access"),
    CorepressorDock(reader=ncor, free=occupied, bound=held).named("l07b_gk_pparg_ncor1_dock"),
    # Dock release and the liganded exchange of l07_fabp4_pparg_gk both
    # draw the docked element. Its one policy sits here with the owner.
    Access(pool=held).named("l07b_gk_pparg_held_access"),
    GkOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
             available=occupied, message=message).named("l07b_gk_pparg_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l07b_gk_pparg_message_decay"),
    GkResponse(supply=supply.produce, message=message).named("l07b_gk_pparg_induction"),
)
start: dict[Stock, Quantity] = {
    site: 0.001 * U, occupied: 0 * U, held: 0 * U, **{s: 0 * U for s in cytosolic},
}
