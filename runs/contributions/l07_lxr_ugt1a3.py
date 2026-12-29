"""R-HSA-9029517 and R-HSA-9029580. Oxysterol swaps NCoR for NCOA1
on LXR alpha at the UGT1A3 gene.

Verreault 2006 (PMID 16871576, human hepatic cells and human UGT1A
transgenic mice; mutagenesis, EMSA and ChIP) identifies a functional
LXR response element in the UGT1A3 promoter. LXR alpha activators
raise UGT1A3 mRNA and the formation of CDCA-24 and LCA-24
glucuronides, and LXR alpha interacts with SRC-1alpha and NCoR. No
fold, rate or occupancy is given. That the agonist releases NCoR
and admits the coactivator on this gene is the Reactome reading of
those contacts, not a measured exchange.

Available LXR alpha of l04_mir613 occupies a supplied response
element, with RXR implicit and permissive as in l04_abca1_ppara.
The occupied element then has two exclusive fates. Unliganded, it
takes one NCOR1 from the pool of l10_ppara and is silent. Liganded,
it lets NCoR go and takes one free NCOA1 of l07_ncoa1. Read the
24S-hydroxycholesterol of l06_cyp39a1 and the ER
25-hydroxycholesterol of l06_ch25h together as the agonist, with
one shared half response of 1 U. The ligand held on at most 0.001 U
of gene is neglected against those pools, so it is read and not
spent.

Which partner limits depends on the sterol. Without agonist NCOR1
is the partner taken: each held gene withholds one NCOR1 from PPARA
masking, the ABCA1 hold, Rev-erb silencing and the SETD5 and THAP7
partitions, and an agonist pulse returns it. With agonist NCOA1 is
the partner taken, away from ESR1, PPARA coactivation at FABP1 and
ABCA1, and ZIP67 competition. LXR alpha held in either state is lost
to the ABCA1 NCoR hold. The coactivated gene makes a message that
raises the one existing UGT1A3 supply of l08_thyroxine. More enzyme
takes more luminal UDP-glucuronate for chenodeoxycholate
24-glucuronide in l05_cdca24 and for thyroxine, against UGT1A1 and
the other users of that donor.

Conditional: LXR alpha, NCOR1, NCOA1 and both oxysterols start at
zero, so the basal UGT1A3 supply is unchanged by default. The
element is 0.1% of the 1 U background locus weight, as for ABCA1.
Compare an oxysterol pulse at matched LXR alpha and NCOR1 with 0 or
0.5 U NCOA1. LXR beta, RXR beta, HDAC3, TBL1 and GPS2 are not
assigned. Total hepatocyte RXRB (PMID 35579278, EV2 Tab3 row 3974,
2.54e4 copies per cell) does not set a nuclear partner amount here.

Count one element and one LXR alpha in each occupied state, one
NCOR1 in the held state and one NCOA1 in the coactivated state.
UGT1A3 keeps its one supply and one loss. Implemented and parsed
only, not run.
"""
from cellmodel import (
    Component, Flow, Quantity, Stock, T, U, control, cycle, form, move, parameter, reads_amount,
    reads_flow, spend,
)
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l08_thyroxine as conj, transcription as tx, translation as tr
from runs.contributions.l04_mir613 import receptor as lxr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l06_ch25h import ligand as sterol25
from runs.contributions.l06_cyp39a1 import sterol as sterol24
from runs.contributions.l07_ncoa1 import free as ncoa1
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_ppara import ncor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class LxrElement(PromoterBinding):
    source = (
        "PMID 16871576. One LXR alpha, with implicit RXR, per element. "
        "Borrow the open-dependent 1/(U T) capture and 2 T residence."
    )


class LigandSwitch(Component):
    source = (
        "PMID 16871576 for the NCoR and SRC-1 contacts. One NCOR1 or one "
        "NCOA1 per occupied element. Borrow the 1/(U T) capture and 2 T "
        "residence used for PPARA masking and coactivation. Assume NCoR "
        "capture in proportion to the unliganded fraction, NCOA1 capture "
        "in proportion to the liganded fraction, and an agonist-driven "
        "NCoR release that equals the basal release at saturation. The "
        "summed sterols are a proxy for nuclear agonist with an assumed "
        "1 U half response. Their relative potency is unknown."
    )
    corepressor: Stock = reads_amount(U)
    coactivator: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    displacement = parameter(0.5 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    hold = cycle(rate=association * corepressor * occupied * half / (half + first + second),
                 per_cycle=[spend(1, corepressor), move(1, occupied, held)], publish_extent=True)
    unhold = cycle(rate=release * held,
                   per_cycle=[form(1, corepressor), move(1, held, occupied)])
    displace = cycle(rate=displacement * held * (first + second) / (half + first + second),
                     per_cycle=[form(1, corepressor), move(1, held, occupied)], publish_extent=True)
    bind = cycle(rate=association * coactivator * occupied * (first + second) / (half + first + second),
                 per_cycle=[spend(1, coactivator), move(1, occupied, active)], publish_extent=True)
    detach = cycle(rate=release * active,
                   per_cycle=[form(1, coactivator), move(1, active, occupied)])


class Ugt1a3Output(MNTTemplate):
    source = "Borrow the l04_mnt completion share per coactivated element, with export implicit."


class Ugt1a3Delivery(Component):
    source = (
        "Lump translation, ER insertion and folding into the existing "
        "UGT1A3 supply. Assume a 0.001 U message midpoint and at most "
        "another 0.1 U/T, a doubling of basal supply. Ribosome and SEC61 "
        "use are absorbed here."
    )
    message: Stock = reads_amount(U)
    supply: Flow = reads_flow(U / T)
    maximum = parameter(0.1 * U / T, nonnegative=True)
    induce = control(target=supply, replace=supply.baseline + maximum * message / (0.001 * U + message))


vacant, bound, held, active = sites = tuple(cell.stock(nucleus, key, U) for key in (
    "ugt1a3_lxre", "ugt1a3_lxr_rxr", "ugt1a3_lxr_rxr_ncor1", "ugt1a3_lxr_rxr_ncoa1",
))
message = cell.stock(cytosol, "ugt1a3_induced_message", U)
inactive = cell.stock(cytosol, "ugt1a3_inactive_message", U)
# The one owner of UGT1A3 supply stays in l08_thyroxine.
supply, = (p for p in conj.parts if isinstance(p, pt.Synthesis) and p.protein.key == conj.ugt.key)
# LXR alpha, NCOR1 and NCOA1 each have one policy with their owners.
# The occupied element is drawn by receptor release and by the switch,
# so its policy is here. The held and coactivated states are drawn
# only by the switch.
parts: tuple[Component, ...] = (
    LxrElement(free=lxr, vacant=vacant, bound=bound, opened=ac.opened,
               closed=ac.closed).named("l07b_ugt1a3_lxr_binding"),
    Access(pool=bound).named("l07b_ugt1a3_lxr_access"),
    LigandSwitch(corepressor=ncor, coactivator=ncoa1, occupied=bound, held=held, active=active,
                 first=sterol24, second=sterol25).named("l07b_ugt1a3_ligand_switch"),
    Ugt1a3Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                 available=active, message=message).named("l07b_ugt1a3_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l07b_ugt1a3_message_decay"),
    Ugt1a3Delivery(message=message, supply=supply.produce).named("l07b_ugt1a3_induced_delivery"),
)
start: dict[Stock, Quantity] = {
    vacant: 0.001 * U, **{s: 0 * U for s in (bound, held, active, message, inactive)},
}
