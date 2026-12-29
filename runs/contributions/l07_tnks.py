"""An optional cytosolic tankyrase route competes for mobile Axin.

O95271 PMID 19759537 links TNKS and Axin turnover. PMID 21478859
supports PAR-directed RNF146 recognition and ubiquitylation. Use two
ADP-ribose units as the shortest model polymer with an internal linkage,
not a measured recognition threshold. Assume committed Axin leaves the
LRP6-accessible pool on first modification. No reverse editing during
this pulse. Keep ADP-ribose equivalents with the cargo through disposal.

Compare 0 and 0.25 U active TNKS at equal RNF146 and WNT inputs.
Follow LRP6 capture and proteasome occupancy. Include all intermediate
and retired units in Axin accounting. One ADP-ribose in mono and two
in each downstream state count the NAD spent and nicotinamide returned.
Ubiquitin donor packages follow the existing cytosolic ligase budget.

Reactome R-HSA-3640844 (release 99, Reaction, cytosol): RNF146 binds
the ADP-ribosylated AXIN:TNKS complex before it ubiquitinates AXIN.
PMID 21478859 and 21799911 (cultured human cells): RNF146 binds
poly(ADP-ribose) through its WWE domain, and its loss raises AXIN.
PMID 22267412 (crystal structure and binding assays): the WWE domain
recognises iso-ADP-ribose, the internal unit with the ribose-ribose
bond, which is what the two-unit polymer here stands for. PMID
25327252 (structure and in vitro assays): that binding switches the
RING to its active state. So the commitment is an explicit docking
step followed by transfer, and RNF146 is held while docked. No rate
is taken from these papers.

Free RNF146 is the partner that becomes limiting: tagging can no
longer exceed the docked amount, so a PAR-AXIN pulse above the RNF146
supply waits in the polymer stock and proteasome delivery of AXIN
saturates. Docked RNF146 is also shielded from its own first-order
loss. Tankyrase is not part of the RNF146-held complex here: it has
left PAR-AXIN after the second unit. Implemented without execution.

Reactome R-HSA-3640862 (release 99, Reaction, cytosol): TNKS1 or
TNKS2 binds AXIN before R-HSA-3640858 modifies it. PMID 19759537
(SW480 and HEK293 cells, two-hybrid and pulldown): both tankyrases
bind a short conserved N-terminal segment of AXIN1 and AXIN2, the
tankyrase-binding domain. No affinity or rate is taken from it. So
ribosylation is no longer a lumped encounter: tankyrase holds one
AXIN, adds each unit to the held AXIN and is released after the
second. This replaces the earlier assumption that AXIN leaves the
mobile pool only on first modification. It now leaves on binding and
can return unmodified.

Free tankyrase is the partner that becomes limiting. Ribosylation
saturates at the tankyrase amount when mobile AXIN is in excess, and
held tankyrase is shielded from self-marking in l09_rnf146_tnks and
from first-order loss. Held AXIN is unavailable to LRP6 capture and
the destruction complex while it waits. Count AXIN and tankyrase in
the two held stocks as well.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import protein_turnover as pt
from runs.contributions.l06_cdk14 import axin
from runs.contributions.l06_ldh4 import nad
from runs.contributions.l06_nnmt import nicotinamide
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_turnover import Access, free, Process
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AxinRibosylation(Component):
    source = (
        "O95271. R-HSA-3640862 then R-HSA-3640858, PMID 19759537. "
        "Assumed, replaceable values: 1:1 binding at 1/(U T) with "
        "2 T residence, and equal initiation and extension at "
        "0.5/(U T) of NAD per held unit, borrowing SIRT1 donor "
        "scale. At unit NAD and dilute pools this reproduces the "
        "former lumped 0.5/(U² T). Protons implicit. One active "
        "TNKS unit per catalytic site, released after the second "
        "unit or on escape. A mono-modified AXIN that escapes can "
        "be picked up again by either tankyrase."
    )
    enzyme: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    held_first: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    bind = cycle(rate=association * enzyme * mobile,
                 per_cycle=[move(1, mobile, held), spend(1, enzyme)], publish_extent=True)
    unbind = cycle(rate=release * held,
                   per_cycle=[move(1, held, mobile), form(1, enzyme)])
    initiate = cycle(
        rate=activity * held * substrate,
        per_cycle=[move(1, held, held_first), move(1, substrate, product)], publish_extent=True,
    )
    extend = cycle(
        rate=activity * held_first * substrate,
        per_cycle=[move(1, held_first, polymer), form(1, enzyme), move(1, substrate, product)],
        publish_extent=True,
    )
    escape_first = cycle(rate=release * held_first,
                         per_cycle=[move(1, held_first, first), form(1, enzyme)])
    rebind_first = cycle(rate=association * enzyme * first,
                         per_cycle=[move(1, first, held_first), spend(1, enzyme)])


class AxinCommitment(Component):
    source = (
        "R-HSA-3640844 then R-HSA-3640861, PMID 21478859, 22267412 "
        "and 25327252. Assumed, replaceable values: one RNF146 "
        "docks on one PAR client at 1/(U T) with 2 T residence, "
        "and a docked ligase passes one E2 package at 1/(U T), "
        "the former lumped 1/(U² T) commitment at unit ligase. "
        "Only docked RNF146 transfers. Chain length is pooled. "
        "Release of the ligase at transfer is assumed. Reactome "
        "keeps it on the tagged complex."
    )
    ligase: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    docking = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=docking * ligase * client,
                 per_cycle=[move(1, client, bound), spend(1, ligase)], publish_extent=True)
    undock = cycle(rate=escape * bound,
                   per_cycle=[move(1, bound, client), form(1, ligase)])
    tag = cycle(rate=transfer * bound * donor,
                per_cycle=[move(1, bound, tagged), spend(1, donor), form(1, ligase)],
                publish_extent=True)


tnks = cell.stock(cytosol, "active_tnks", U)
ligase = cell.stock(cytosol, "active_rnf146", U)
# One TNKS on one AXIN, before and after the first ADP-ribose.
held = cell.stock(cytosol, "tnks_axin", U)
held_mono = cell.stock(cytosol, "tnks_axin_mono_adpr", U)
mono = cell.stock(cytosol, "axin_mono_adpr", U)
poly = cell.stock(cytosol, "axin_di_adpr", U)
# One RNF146 on one two-unit PAR-AXIN. Counts in both AXIN and RNF146 totals.
docked = cell.stock(cytosol, "rnf146_axin_di_adpr", U)
tagged = cell.stock(cytosol, "tagged_axin_di_adpr", U)
occupied = cell.stock(cytosol, "proteasome_axin_di_adpr", U)
retired = cell.stock(cytosol, "retired_axin_di_adpr", U)
start: dict[Stock, Quantity] = {stock: 0 * U for stock in (
    tnks, ligase, held, held_mono, mono, poly, docked, tagged, occupied, retired)}
writer = AxinRibosylation(
    enzyme=tnks, mobile=axin, held=held, held_first=held_mono, first=mono, polymer=poly,
    substrate=nad, product=nicotinamide,
)
parts: tuple[Component, ...] = (
    writer, AxinCommitment(ligase=ligase, client=poly, bound=docked, donor=donor, tagged=tagged),
    # Free RNF146 is now drawn by docking and by its first-order loss.
    Access(pool=ligase).named("l09b_rnf146_access"),
    # Active TNKS is drawn by AXIN binding, its first-order loss and self-marking
    # in l09_rnf146_tnks. One policy, here.
    Access(pool=tnks).named("l09b_active_tnks_access"),
    Delivery(extracted=tagged, available=free, occupied=occupied).named("deliver_axin"),
    # l09_usp34_par_axin strips the RNF146 tag beside proteasome delivery. One policy, here.
    Access(pool=tagged).named("tagged_axin_di_adpr_access"),
    Process(bound=occupied, free=free, products=retired).named("process_axin"),
    *(process for stock in (tnks, ligase) for process in (
        pt.synthesis(stock, 0 * U / T, source="Optional active cytosolic cohort."),
        pt.degradation(stock, 0.1 / T, source="Borrow cytosolic ligase lifetime of 10 T."),
    )),
)
