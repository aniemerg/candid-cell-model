"""R-HSA-1112609. OCT4 and SOX2 on the POU5F1 regulatory element.

Boyer 2005 (PMID 16153702, human embryonic stem cells, genome-scale
location analysis) reports that OCT4, SOX2 and NANOG co-occupy a
substantial portion of their targets and form autoregulatory loops.
Babaie 2007 (PMID 17068183, OCT4 knockdown in a human ES line)
places SOX2 and NANOG under OCT4. Brown 2011 (PMID 21630377) has
SMAD2/3 taking part in control of the core network. None of these
abstracts gives an element, a rate, an occupancy or, for SMAD2/3,
a direction.

Build the part the cell can carry: the OCT4 arm of the loop. One
free nuclear OCT4 of l06_oct4 and one available SOX2 of l05_sox2
take a supplied element together, in one concerted reversible step.
The occupied element templates the existing OCT4 message, which the
existing translations turn back into nuclear OCT4. So OCT4 output
now depends on OCT4 and SOX2, and the loop closes through shared
ribosomes and LIN28A-assisted starts.

Either partner can limit. Each occupied element withholds one SOX2
from the MITF-M promoter of l05_sox2 and from AKT handling, and one
OCT4 from its own loss.

A message with a source needs a loss. l06_oct4 held a stable pulse.
Add the standard decay of the free message here. The LIN28A-bound
message is not drawn by it and so outlasts the free one. That is a
consequence of the existing states, not a measured protection.

Conditional on a pluripotent nucleus. Elements, OCT4 and SOX2 all
start at zero. Supply 0.001 U of background locus weight with both
factors and compare OCT4 made with and without SOX2. NANOG, ZSCAN10,
SALL4 and FOXP1-ES have no stock. PRDM14 and nuclear SMAD2:SMAD4
exist but their effect at this element is not given by these
sources. All six are unknown here, not zero.

Count one element, one OCT4 and one SOX2 per occupied state. OCT4
keeps its two translations and one loss. Implemented and parsed
only, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l06_oct4 as pou, transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l05_sox2 import free as sox2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class CompositeBinding(Component):
    source = (
        "PMID 16153702 for co-occupancy. One OCT4 and one SOX2 per "
        "element. Borrow the open-dependent promoter gate and a ternary "
        "1/(U² T) capture with 2 T residence, as for LEF1 with "
        "beta-catenin. The concerted step absorbs the order of binding "
        "and the cooperativity of the pair on DNA."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=association * first * second * ac.recruitable.of(vacant, opened, closed),
                 per_cycle=[spend(1, first), spend(1, second), move(1, vacant, bound)],
                 publish_extent=True)
    leave = cycle(rate=release * bound,
                  per_cycle=[form(1, first), form(1, second), move(1, bound, vacant)])


class Pou5f1Output(MNTTemplate):
    source = "Borrow the l04_mnt completion share per occupied element, with rapid export."


vacant, bound = sites = tuple(cell.stock(nucleus, key, U) for key in (
    "pou5f1_element_vacant", "pou5f1_oct4_sox2",
))
inactive = cell.stock(cytosol, "oct4_inactive_message", U)
# SOX2 has its one policy in l05_sox2. Free OCT4 and the free OCT4
# message each gain a second draw here, so their policies are added in
# their owner's file, l06_oct4. Both element states are drawn by one
# component.
parts: tuple[Component, ...] = (
    CompositeBinding(first=pou.oct4, second=sox2, vacant=vacant, bound=bound, opened=ac.opened,
                     closed=ac.closed).named("l07b_pou5f1_oct4_sox2_binding"),
    Pou5f1Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                 available=bound, message=pou.message).named("l07b_pou5f1_output"),
    tr.MessageDecay(message=pou.message, inactive=inactive).named("l07b_oct4_message_decay"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*sites, inactive)}
