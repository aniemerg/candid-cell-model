"""RNF146 also tags auto-ADP-ribosylated tankyrase, which competes with PAR-AXIN.

Reactome R-HSA-3640861 (release 99, Reaction, cytosol): RNF146 in the
RibC-AXIN:TNKS:RNF146 complex ubiquitinates ADP-ribosylated AXIN. Its
summation adds that RNF146 ubiquitinates AXIN, tankyrase and itself.
PMID 21799911 (cultured human cells, RNAi): RNF146 destabilises TNKS1
and TNKS2, and tankyrase auto-PARsylation leads to their proteasomal
loss through RNF146. PMID 21478859 (cultured human cells): RNF146
binds poly(ADP-ribose) and promotes loss of PARsylated proteins. PMID
19759537 (cultured human cells): a tankyrase inhibitor stabilises
axin. No rate constant is reported in these papers.

The AXIN branch of the event is held in l07_tnks: docking of RNF146
on PAR-AXIN, transfer of one package with the ligase released, then
proteasome delivery, with USP34 reversal in l09_usp34_par_axin. This
file adds the tankyrase branch with the same docking and transfer
equation. Each tankyrase marks itself with a two-unit polymer from
NAD, stays able to bind and modify AXIN, and becomes a second client
of the same free RNF146. Only free tankyrase marks itself and only
free marked tankyrase docks RNF146. Reactome keeps tankyrase on AXIN
through both steps, which is not resolved here.

Next consumers. Free RNF146 is split between PAR-AXIN and marked
tankyrase, so a tankyrase pulse slows AXIN tagging while it lasts.
Loss of tankyrase then lowers AXIN ribosylation, which leaves more
mobile AXIN for LRP6 and the destruction complex. Released partners:
RNF146 returns at transfer or escape, the proteasome slot at
processing. ADP-ribose equivalents stay with the retired cargo as in
l07_tnks, since no glycohydrolase is built. RNF146 self-tagging is
not separated from its first-order loss in l07_tnks.

Silent without the optional tankyrase cohorts. Compare tagged
PAR-AXIN, mobile AXIN and total tankyrase at equal tankyrase input
across RNF146 supply. Implemented without execution. Illustrative,
not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l07_tnks import (
    AxinCommitment, AxinRibosylation, axin, ligase, mono, nad, nicotinamide, poly, tnks,
)
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_tnks2 import active as tnks2
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class TankyraseSelfMark(Component):
    source = (
        "PMID 21799911 and 19759537 for auto-PARsylation before "
        "loss. Assumed, replaceable: two successive transfers at "
        "the l07_tnks per-transfer scale of 0.5/(U T) are lumped "
        "as one 0.25/(U T) step that spends two NAD and returns "
        "two nicotinamide. Protons implicit. Two units stand for "
        "the shortest polymer with an internal linkage."
    )
    enzyme: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    automodification = parameter(0.25 / (U * T), nonnegative=True)
    mark = cycle(rate=automodification * enzyme * substrate,
                 per_cycle=[move(1, enzyme, marked), move(2, substrate, product)],
                 publish_extent=True)


class TankyraseCommitment(AxinCommitment):
    source = (
        "R-HSA-3640861 summation, PMID 21799911 and 21478859. "
        "Borrow the l07_tnks PAR-AXIN values unchanged: docking "
        "at 1/(U T), 2 T residence, one package at 1/(U T) and "
        "the ligase released at transfer. Equal affinity for both "
        "clients is assumed."
    )


steps: list[Component] = []
start: dict[Stock, Quantity] = {}
for key, enzyme in (("tnks", tnks), ("tnks2", tnks2)):
    marked, held, held_mono, docked, tagged, busy, retired = states = tuple(
        cell.stock(cytosol, name.format(key), U) for name in (
            "{}_di_adpr", "{}_di_adpr_axin", "{}_di_adpr_axin_mono_adpr", "rnf146_{}_di_adpr",
            "tagged_{}_di_adpr", "proteasome_{}_di_adpr", "retired_{}_di_adpr",
        )
    )
    start.update(dict.fromkeys(states, 0 * U))
    steps.extend((
        TankyraseSelfMark(enzyme=enzyme, marked=marked, substrate=nad,
                          product=nicotinamide).named("l09b_" + key + "_self_mark"),
        # The marked enzyme keeps its catalytic site. Docked enzyme is not counted as active.
        AxinRibosylation(enzyme=marked, mobile=axin, held=held, held_first=held_mono, first=mono,
                         polymer=poly, substrate=nad,
                         product=nicotinamide).named("l09b_par_" + key + "_axin"),
        TankyraseCommitment(ligase=ligase, client=marked, bound=docked, donor=donor,
                            tagged=tagged).named("l09b_rnf146_" + key),
        Delivery(extracted=tagged, available=free, occupied=busy).named("l09b_deliver_" + key),
        Process(bound=busy, free=free, products=retired).named("l09b_process_" + key),
        degradation(marked, 0.1 / T, source="Borrow the unmarked 10 T lifetime so marking alone is not a protection."),
        Access(pool=marked).named("l09b_par_" + key + "_access"),
    ))
# Marked, docked, tagged, proteasome-bound and retired each count one
# tankyrase with two ADP-ribose units. The two AXIN-holding stocks add one
# AXIN, the second with one more ADP-ribose. Docked adds one RNF146. Tagged and
# proteasome-bound carry one package. Unmarked tankyrase keeps the policy
# published with its declaration. RNF146 keeps the one in l07_tnks.
parts: tuple[Component, ...] = tuple(steps)
