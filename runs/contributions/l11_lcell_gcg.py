"""Beta-catenin with TCF7L2 drives proglucagon supply in an intestinal L cell.

With a vacant GCG enhancer cohort vary nuclear beta-catenin or free
TCF7L2 and compare ER proglucagon, PC1/3 products, amidated GLP-1 and
GLP1R capture. Sec61 sites and ribosomes are shared with other
secretory clients. Each engaged enhancer holds one TCF7L2 and one
beta-catenin and returns both. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l06_secretory as entry, transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l09_kdm2a import client as beta_catenin
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_pias4_sumo import tcf
from runs.contributions.l11_lcell_glp1 import er
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class GcgEnhancer(Component):
    source = (
        "R-HSA-381799, event references PMID 12540594, PMID 1499644, "
        "PMID 16728727 and PMID 16219666. Yi, Brubaker and Jin 2005 "
        "J Biol Chem 280:1457 beta-catenin and TCF-4, the TCF7L2 "
        "product Q9NQB0, activate proglucagon transcription in "
        "intestinal endocrine cells through the G2 enhancer and not in "
        "pancreatic alpha cells. Assume one TCF7L2 and one nuclear "
        "beta-catenin per engaged enhancer, concerted 1/(U² T) capture "
        "gated by the shared open-chromatin fraction and 2 T residence, "
        "borrowed from the TBL Wnt site. PAX6 and CDX2 assumed "
        "permissive and not counted. The alpha-cell cohort in l02_gcg "
        "is separate."
    )
    vacant: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=association * factor * partner * ac.recruitable.of(vacant, opened, closed),
                 per_cycle=[move(1, vacant, engaged), spend(1, factor), spend(1, partner)])
    leave = cycle(rate=release * engaged,
                  per_cycle=[move(1, engaged, vacant), form(1, factor), form(1, partner)])


class GcgTemplate(MNTTemplate):
    source = (
        "Assume only engaged enhancers contribute, with the small "
        "Pol II completion share used for other inducible loci. "
        "Basal transcription omitted."
    )


class ProglucagonEntry(entry.LuminalTransit):
    source = (
        "P01275 preproglucagon, signal 1-20 by UniProt. Pool targeting, "
        "one Sec61 site and ribosome per chain for 1 T and signal "
        "peptidase action as in l06_secretory, delivering proglucagon "
        "to the L-cell ER pool of l11_lcell_glp1. Templates catalytic."
    )


vacant, engaged = (cell.stock(nucleus, name, U) for name in ("lcell_gcg_g2_vacant", "lcell_gcg_g2_tcf7l2_ctnnb1"))
message, inactive, busy = (cell.stock(cytosol, name, U) for name in (
    "lcell_gcg_mrna", "inactive_lcell_gcg_mrna", "lcell_gcg_sec61_80s"))
parts: tuple[Component, ...] = (
    GcgEnhancer(vacant=vacant, factor=tcf, partner=beta_catenin, engaged=engaged,
                opened=ac.opened, closed=ac.closed).named("l11b_gcg_enhancer"),
    GcgTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=engaged, message=message).named("l11b_gcg_template"),
    # The engaged enhancer is drawn by its own release above and by the
    # VENTX displacement of l07_ventx_tcf_displacement, so its one
    # sharing policy sits here with the owner of the stock.
    Access(pool=engaged).named("lcell_gcg_g2_engaged_access"),
    tr.MessageDecay(message=message, inactive=inactive).named("l11b_gcg_decay"),
    ProglucagonEntry(template=message, channel=entry.site, ribosome=entry.free,
                     complex_=busy, lumen=er).named("l11b_proglucagon_entry"),
)
# Two alleles as a small optional enhancer cohort, the scale used for NOS3.
start: dict[Stock, Quantity] = {vacant: 0.001 * U, engaged: 0 * U, message: 0 * U, inactive: 0 * U, busy: 0 * U}
