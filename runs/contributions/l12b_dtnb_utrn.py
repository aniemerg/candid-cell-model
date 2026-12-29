"""Beta-dystrobrevin on actin-bound utrophin gives syntrophin a nonmuscle site.

UPB-O60941-P46939 (UniProtKB 2026_04, O60941 SUBUNIT and FUNCTION).
The entry states that DTNB interacts with UTRN and the short
dystrophin Dp71 in kidney and liver, with SNTB1, SNTB2 and SNTA1
there, and that it is a scaffold that assembles DMD and SNTA1 at the
basal membrane of kidney cells and liver sinusoids. Those statements
are by similarity to mouse O70585. The one human reference on the
record, PMID 10747910 (Piluso 2000, J Biol Chem 275:15851; two-hybrid
and pull-down), concerns gamma-syntrophins binding the C-terminal
region of dystrophin and related proteins, and supports DTNB with
Dp71, SNTG1 and SNTG2. So the utrophin contact and the syntrophin
recruitment are borrowed from mouse and marked as such.

Follow the muscle pattern of l02_dgc_dtna on the cortical utrophin of
l01_utrophin. DTNB joins a utrophin span on actin and then holds one
alpha1-syntrophin. That syntrophin comes from the pool the dystrophin
and DTNA routes and their second site already share, so an epithelial
DTNB cohort lowers what the muscle-type complex can dock, and the
reverse. A span carrying DTNB does not uncover, so its fourteen ACTB
stay masked from MYO1A-accessible tracks for longer.

Reconcile locations: cytoplasmic DTNB meets utrophin at the cortex.
The listed postsynaptic utrophin is one context. This module uses the
basal epithelial one. Nuclear DTNB and its reported repression of the
SYN1 promoter (PMID 27223470) are not modeled. UTRN hepatocyte copies
(7.73e4, PMID 35579278 EV2 Table 3 row 4373) and half-lives (48.26 and
50.953 h, PMID 29449567 Data 2 row 5296) set no U and add no loss.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_utrophin import spans
from runs.contributions.l02_dgc_dtna import snta
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EpithelialScaffold(Component):
    source = (
        "UniProt O60941, by similarity to mouse. No affinities. "
        "Assumed: one DTNB per utrophin span and one syntrophin per "
        "DTNB, the single-site choice of l02_dgc_dtna. Ordered "
        "recruitment with reverse-order release. Borrow its 1/(U T) "
        "association and 0.1/T release. SNTA1 stands for the "
        "syntrophin isoforms listed for kidney and liver."
    )
    span: Stock = reads_amount(U)
    dtnb: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    snta: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.1 / T, nonnegative=True)
    recruit = cycle(rate=capture * span * dtnb,
                    per_cycle=[move(1, span, scaffold), spend(1, dtnb)], publish_extent=True)
    detach = cycle(rate=release * scaffold, per_cycle=[move(1, scaffold, span), form(1, dtnb)])
    dock = cycle(rate=capture * scaffold * snta,
                 per_cycle=[move(1, scaffold, assembled), spend(1, snta)], publish_extent=True)
    undock = cycle(rate=release * assembled,
                   per_cycle=[move(1, assembled, scaffold), form(1, snta)])


dtnb = cell.stock(cytosol, "available_dtnb", U)
scaffold = cell.stock(cytosol, "utrn_actb14_dtnb", U)
assembled = cell.stock(cytosol, "utrn_actb14_dtnb_snta1", U)
# Utrophin spans and SNTA1 keep the policies published in l12_plekha2 and
# l01_dmd_snta1. The three new pools are drawn by this component alone.
parts: tuple[Component, ...] = (
    EpithelialScaffold(span=spans, dtnb=dtnb, scaffold=scaffold, snta=snta,
                       assembled=assembled).named("l12b_dtnb_utrn_scaffold"),
)
# Compare syntrophin docked on the dystrophin anchor and MYO1A-accessible
# ACTB at equal utrophin and SNTA1 as DTNB varies. Each new state holds one
# UTRN and fourteen ACTB already counted by its span. Assembled adds one
# SNTA1. A closed DTNB pulse, absent by default.
start: dict[Stock, Quantity] = {dtnb: 0 * U, scaffold: 0 * U, assembled: 0 * U}
