"""R-HSA-9692250. WT1, SF-1, GATA4 and FOG2 on the SRY promoter.

Hossain and Saunders 2001 (PMID 11278460) make human SRY a direct
WT1 target through EGR1-like sites in the core promoter. Shimamura
1997 (PMID 9815658, HeLa and Sertoli cotransfection, EMSA) finds
binding and activation by the minus-KTS forms. De Santa Barbara 2001
(PMID 11207191) has SF-1 binding the NHR1 site and activating the
human promoter. Miyamoto 2008 (PMID 18445271, mouse, pig and human
promoters) reports GATA4 and WT1 synergy that needs WT1 on DNA but
not GATA4 on DNA, with the plus-KTS form stronger. It cites the
loss of Sry expression in mice whose GATA4 cannot bind FOG2. None
of these gives a rate or occupancy.

Order the assembly as an allocation rule. Promoter-competent WT1 of
l07_wt1 opens a supplied site, with no isoform assigned. SF-1 then
takes its own element. GATA4 arrives through WT1 and ZFPM2 through
GATA4. A WT1 and GATA4 state without SF-1 is left out to keep four
occupied states. Release runs in reverse.

Each state holds its partners out of the shared pools. WT1 is lost
to CDH1 and SNAI1, SF-1 to CYP19A1, INHA, CYP11A1, the SOX9 enhancer
and AMH, GATA4 to NPPA, GIP, AMH and CDK4 marking. Which is scarcest
follows the amounts supplied: only SF-1 is present by default. The
message is translated on shared ribosomes into the nuclear SRY of
l07_sry_sox9, which loads the SOX9 enhancer beside SF-1. That SOX9
then opens AMH. Fast nuclear entry is folded into completion.

Conditional on an XY pre-Sertoli nucleus. Sites, WT1, GATA4 and
ZFPM2 start at zero. Supply 0.001 U of background locus weight and
vary one partner at matched others. The cAMP and PKA decrease in SF-1
action (PMID 11207191) and Sp1 are not assigned.

Count one site and one WT1 in each occupied state, SF-1 in the last
three, GATA4 in the last two and ZFPM2 in the last. SRY has this
one translation and its one loss in l07_sry_sox9. Implemented and
parsed only, not run.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, external, flow, form, move, parameter, reads_amount, spend,
)
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_nr0b1 import sf1
from runs.contributions.l06_gip_expression import factor as gata4
from runs.contributions.l07_sry_sox9 import sry
from runs.contributions.l07_wt1 import free as wt1
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class SryAssembly(Component):
    source = (
        "PMID 11278460, 11207191, 18445271 for partners. All rates "
        "borrowed: open-dependent 1/(U T) capture and 2 T residence from "
        "the E2F-scale kinetics used for WT1 at CDH1 and SF-1 at CYP19A1, "
        "applied equally to each step. Equal rates absorb the unmeasured "
        "contact energies and the WT1 isoform mix."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    third: Stock = reads_amount(U)
    fourth: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    triple: Stock = reads_amount(U)
    full: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=association * first * ac.recruitable.of(vacant, opened, closed),
                 per_cycle=[spend(1, first), move(1, vacant, single)], publish_extent=True)
    leave = cycle(rate=release * single,
                  per_cycle=[form(1, first), move(1, single, vacant)])
    pair = cycle(rate=association * second * single,
                 per_cycle=[spend(1, second), move(1, single, double)], publish_extent=True)
    unpair = cycle(rate=release * double,
                   per_cycle=[form(1, second), move(1, double, single)])
    join = cycle(rate=association * third * double,
                 per_cycle=[spend(1, third), move(1, double, triple)], publish_extent=True)
    unjoin = cycle(rate=release * triple,
                   per_cycle=[form(1, third), move(1, triple, double)])
    complete = cycle(rate=association * fourth * triple,
                     per_cycle=[spend(1, fourth), move(1, triple, full)], publish_extent=True)
    reopen = cycle(rate=release * full,
                   per_cycle=[form(1, fourth), move(1, full, triple)])


class SryOutput(Component):
    source = (
        "Borrow the l04_mnt Pol II completion share with rapid processing "
        "and export. Assume relative output 0.25, 0.5 and 0.75 for the "
        "first three states against 1 for the full one. Direction only: "
        "WT1 activates alone (PMID 11278460) and each partner adds."
    )
    productive: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    triple: Stock = reads_amount(U)
    full: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    alone = parameter(0.25, within=(0, 1))
    with_sf1 = parameter(0.5, within=(0, 1))
    with_gata4 = parameter(0.75, within=(0, 1))
    _weight = alone * single + with_sf1 * double + with_gata4 * triple + full
    express = flow(source=external("implicit_nucleotides"), target=message,
                   rate=ac.elongation.turnover * productive * _weight / (actb + aldh2 + 1 * U),
                   publish_total=True)


fog2, vacant, single, double, triple, full = nuclear = tuple(cell.stock(nucleus, key, U) for key in (
    "available_zfpm2", "sry_promoter_vacant", "sry_wt1", "sry_wt1_sf1", "sry_wt1_sf1_gata4",
    "sry_wt1_sf1_gata4_zfpm2",
))
message, inactive, engaged = cytosolic = tuple(cell.stock(cytosol, key, U) for key in (
    "sry_message", "sry_inactive_message", "sry_ribosomes",
))
# WT1, SF-1 and GATA4 each already have one policy, in l07_wt1,
# l07_trerf1 and l12_hand2. ZFPM2 is declared here and is drawn by
# its loss and by the promoter, so its policy is here. The five site
# states are drawn only by the assembly.
parts: tuple[Component, ...] = (
    pt.synthesis(fog2, 0 * U / T, source="Optional nuclear ZFPM2 supply."),
    pt.degradation(fog2, 0.1 / T, source="Borrow the free FOG1 10 T lifetime of l07_zfpm1."),
    Access(pool=fog2).named("l07b_zfpm2_access"),
    SryAssembly(first=wt1, second=sf1, third=gata4, fourth=fog2, vacant=vacant, single=single,
                double=double, triple=triple, full=full, opened=ac.opened,
                closed=ac.closed).named("l07b_sry_promoter_assembly"),
    SryOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
              single=single, double=double, triple=triple, full=full,
              message=message).named("l07b_sry_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l07b_sry_message_decay"),
    # The one maker of SRY. l07_sry_sox9 keeps the stock and its loss and has no supply.
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=sry).named("l07b_translate_sry"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear, *cytosolic)}
