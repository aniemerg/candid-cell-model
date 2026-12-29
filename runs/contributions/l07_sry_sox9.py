"""R-HSA-9690414. SRY and SF-1 on the SOX9 testis enhancer.

Knower 2011 (PMID 21412441, human hTES reporter in NT2/D1 cells)
reports that SRY and SF1 cooperate to activate the enhancer, needing
phosphorylated SF1. Sekido and Lovell-Badge 2008 (PMID 18454134,
mouse) place SRY on several elements together with SF1 and describe
cooperative upregulation. Croft 2018 (PMID 30552336, human patients)
finds three synergistic upstream enhancers. Collapse them into one
effective footprint. None of these gives a rate or occupancy.

Assume SF-1 occupies a supplied enhancer first and gives a small
output, and SRY joins only an SF-1 site and gives the full one. The
order is an allocation rule, not a measured sequence. Available
SF-1 is taken as the competent phosphorylated form.

Each occupied enhancer holds one SF-1 out of the shared pool, away
from the CYP19A1, INHA, CYP11A1 and AMH footprints. SRY is new and
private to this site. So SF-1 limits when the other footprints are
loaded and SRY limits a short pulse. The message raises the one
existing nuclear SOX9 supply in l05_foxd3_expression. New SOX9 then
opens the AMH promoter in l07_amh_promoter, which takes SF-1 again,
and reaches HAPLN1 and FOXD3.

Conditional on a pre-Sertoli nucleus. Enhancers and SRY start at
zero. Supply 0.001 U of background locus weight and SRY, either as
a starting amount or through its promoter in l07_sry_promoter, then
compare SF-1 left for the other footprints and SOX9 made, with and
without SRY. SOX9 with SF-1 on this enhancer after SRY has gone is
the separate maintenance event and is not assigned here.

Count one enhancer and one SF-1 in each occupied state and one SRY
in the last. SOX9 keeps its one supply and one loss. SRY is declared
here with its one loss. Its one maker is the translation in
l07_sry_promoter, so there is no effective supply here. Implemented
and parsed only, not run.
"""
from cellmodel import (
    Component, Flow, Quantity, Stock, T, U, control, cycle, external, flow, form, move, parameter,
    reads_amount, reads_flow, spend,
)
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l05_foxd3_expression as crest, transcription as tx, translation as tr
from runs.contributions.l04_nr0b1 import sf1
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class TesAssembly(Component):
    source = (
        "PMID 21412441, 18454134 for partners. All rates borrowed: "
        "open-dependent 1/(U T) capture and 2 T residence from the "
        "E2F-scale kinetics used for SF-1 at CYP19A1, for both steps. "
        "Equal rates absorb the unmeasured cooperative gain and the "
        "several SRY elements of the enhancer."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=association * first * ac.recruitable.of(vacant, opened, closed),
                 per_cycle=[spend(1, first), move(1, vacant, primed)], publish_extent=True)
    leave = cycle(rate=release * primed,
                  per_cycle=[form(1, first), move(1, primed, vacant)])
    join = cycle(rate=association * second * primed,
                 per_cycle=[spend(1, second), move(1, primed, active)], publish_extent=True)
    unjoin = cycle(rate=release * active,
                   per_cycle=[form(1, second), move(1, active, primed)])


class TesOutput(Component):
    source = (
        "Borrow the l04_mnt Pol II completion share with rapid processing "
        "and export. Assume relative output 0.1 with SF-1 alone against 1 "
        "with SRY. Direction only, from cooperation in PMID 21412441."
    )
    productive: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    initiating = parameter(0.1, within=(0, 1))
    _weight = initiating * primed + active
    express = flow(source=external("implicit_nucleotides"), target=message,
                   rate=ac.elongation.turnover * productive * _weight / (actb + aldh2 + 1 * U),
                   publish_total=True)


class SoxDelivery(Component):
    source = (
        "Lump translation and nuclear entry into the existing SOX9 supply. "
        "Assume a 0.001 U message midpoint and at most 0.1 U/T, which "
        "balances the existing 0.1/T loss at 1 U. Ribosome use is absorbed."
    )
    message: Stock = reads_amount(U)
    supply: Flow = reads_flow(U / T)
    maximum = parameter(0.1 * U / T, nonnegative=True)
    induce = control(target=supply, replace=supply.baseline + maximum * message / (0.001 * U + message))


sry, vacant, primed, active = nuclear = tuple(cell.stock(nucleus, key, U) for key in (
    "available_sry", "sox9_tes_vacant", "sox9_tes_sf1", "sox9_tes_sf1_sry",
))
message = cell.stock(cytosol, "sox9_induced_message", U)
inactive = cell.stock(cytosol, "sox9_inactive_message", U)
# The one owner of nuclear SOX9 supply stays in l05_foxd3_expression.
supply, = (p for p in crest.parts if isinstance(p, pt.Synthesis) and p.protein.key == crest.sox9.key)
# SF-1 already has its one policy, in l07_trerf1. SRY is declared here
# and is drawn by its loss and by the enhancer, so its policy is here.
# The three enhancer states are drawn only by the assembly. SRY is
# translated in l07_sry_promoter, so no synthesis is added here.
parts: tuple[Component, ...] = (
    pt.degradation(sry, 0.1 / T, source="Borrow the 10 T free lifetime used for SOX9 and SOX10."),
    Access(pool=sry).named("l07b_sry_access"),
    TesAssembly(first=sf1, second=sry, vacant=vacant, primed=primed, active=active,
                opened=ac.opened, closed=ac.closed).named("l07b_sox9_tes_assembly"),
    TesOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
              primed=primed, active=active, message=message).named("l07b_sox9_tes_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l07b_sox9_message_decay"),
    SoxDelivery(message=message, supply=supply.produce).named("l07b_sox9_induced_delivery"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear, message, inactive)}
