"""R-HSA-9692135. SOX9, SF-1 and GATA4 assemble on the AMH promoter.

De Santa Barbara 1998 (PMID 9774680, human AMH proximal promoter,
COS-7 transfection and binding assays) reports SOX9 on the SOX site,
SF-1 on its adjacent element, direct contact between the SOX9 DNA
binding domain and the SF-1 C-terminal region, and cooperation.
Arango 1999 (PMID 10571183, mouse promoter mutants) finds the SOX9
site essential for initiation and the SF-1 site a quantitative
regulator. Tremblay and Viger 1999 (PMID 10446911) report GATA-4
synergy through direct contact with SF-1 that does not absolutely
need GATA binding to DNA. None of them gives a rate or occupancy.

So order the assembly. SOX9 opens a supplied site, SF-1 joins only
a SOX9 site and GATA4 joins only through SF-1. Release runs in the
reverse order. SF-1 alone at this promoter is left out. Each state
holds its partners out of the shared nuclear pools, so the scarcest
of them limits the next step. Held SF-1 is lost to the CYP19A1,
INHA and CYP11A1 footprints, SOX9 to HAPLN1 and FOXD3, GATA4 to
NPPA, GIP and CDK4 marking. Which is scarcest is set by the amounts
supplied, not here: SF-1 starts at 0.5 U and the other two at zero.

Conditional on a Sertoli-like nucleus. Sites start at zero. Supply
0.001 U of background locus weight with SOX9 and GATA4, then vary
one partner at matched others. Follow the three free pools, the
other SF-1 footprints and AMH message. The message decays and goes
no further. No precursor translation, cleavage or secretion, and
no link to the external AMH pulses of l12_amhr2 and l08_amh. DAX-1
and WT1 at this promoter are not assigned.

Count one site and one SOX9 in each occupied state, one SF-1 in the
last two and one GATA4 in the last. No protein supply or loss is
added. Implemented and parsed only, not run.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, external, flow, form, move, parameter, reads_amount, spend,
)
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_nr0b1 import sf1
from runs.contributions.l05_foxd3_expression import sox9
from runs.contributions.l06_gip_expression import factor as gata4
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class AmhAssembly(Component):
    source = (
        "PMID 9774680, 10571183, 10446911 for partners and order. All "
        "rates borrowed: open-dependent 1/(U T) capture and 2 T residence "
        "from the E2F-scale promoter kinetics used for SF-1 at CYP19A1, "
        "applied equally to each step. Equal rates absorb the unmeasured "
        "gain in residence from the SOX9 to SF-1 and SF-1 to GATA4 contacts."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    third: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    full: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=association * first * ac.recruitable.of(vacant, opened, closed),
                 per_cycle=[spend(1, first), move(1, vacant, primed)])
    leave = cycle(rate=release * primed,
                  per_cycle=[form(1, first), move(1, primed, vacant)])
    pair = cycle(rate=association * second * primed,
                 per_cycle=[spend(1, second), move(1, primed, paired)], publish_extent=True)
    unpair = cycle(rate=release * paired,
                   per_cycle=[form(1, second), move(1, paired, primed)])
    join = cycle(rate=association * third * paired,
                 per_cycle=[spend(1, third), move(1, paired, full)], publish_extent=True)
    unjoin = cycle(rate=release * full,
                   per_cycle=[form(1, third), move(1, full, paired)])


class AmhOutput(Component):
    source = (
        "Borrow the l04_mnt Pol II completion share with rapid processing "
        "and export. Assume relative output 0.25 with SOX9 alone and 0.5 "
        "with SF-1, against 1 with GATA4. Direction only, from initiation "
        "without the SF-1 site (PMID 10571183) and synergy (PMID 10446911)."
    )
    productive: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    full: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    initiating = parameter(0.25, within=(0, 1))
    cooperative = parameter(0.5, within=(0, 1))
    _weight = initiating * primed + cooperative * paired + full
    express = flow(source=external("implicit_nucleotides"), target=message,
                   rate=ac.elongation.turnover * productive * _weight / (actb + aldh2 + 1 * U),
                   publish_total=True)


vacant, primed, paired, full = sites = tuple(cell.stock(nucleus, key, U) for key in (
    "amh_promoter_vacant", "amh_sox9", "amh_sox9_sf1", "amh_sox9_sf1_gata4",
))
message = cell.stock(cytosol, "amh_message", U)
inactive = cell.stock(cytosol, "amh_inactive_message", U)
# Each partner pool already has its one policy, in l02_hapln1_supply,
# l07_trerf1 and l12_hand2. The four site states are drawn only by the
# assembly below. A later user of one adds its policy here.
parts: tuple[Component, ...] = (
    AmhAssembly(first=sox9, second=sf1, third=gata4, vacant=vacant, primed=primed, paired=paired,
                full=full, opened=ac.opened, closed=ac.closed).named("l07b_amh_promoter_assembly"),
    AmhOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
              primed=primed, paired=paired, full=full, message=message).named("l07b_amh_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l07b_amh_message_decay"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*sites, message, inactive)}
