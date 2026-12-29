"""R-HSA-9029580. NCOA1 joins liganded LXR alpha on the UGT1A3 gene.

Verreault 2006 (PMID 16871576, human hepatic cells and human UGT1A
transgenic mice; mutagenesis, EMSA and ChIP) identifies a functional
LXR response element in the UGT1A3 promoter. LXR alpha activators
raise UGT1A3 mRNA and the formation of CDCA-24 and LCA-24
glucuronides, and LXR alpha interacts with SRC-1alpha and NCoR. No
fold, rate or occupancy is given.

Available LXR alpha of l04_mir613 occupies a supplied response
element, with RXR implicit and permissive as in l04_abca1_ppara.
Free NCOA1 of l07_ncoa1 then joins, and only when an LXR agonist is
present. Read the 24S-hydroxycholesterol of l06_cyp39a1 and the ER
25-hydroxycholesterol of l06_ch25h together as that agonist, at a
half response of 1 U. The ligand held on at most 0.001 U of gene is
neglected against those pools, so it is read and not spent.

NCOA1 is the partner that limits: it starts absent and is shared
with ESR1, PPARA at FABP1 and ABCA1, and ZIP67 competition, each of
which loses the NCOA1 held here. LXR alpha held here is lost to the
ABCA1 NCoR hold. The coactivated gene makes a message that raises
the one existing UGT1A3 supply of l08_thyroxine. More enzyme then
takes more luminal UDP-glucuronate for chenodeoxycholate
24-glucuronide in l05_cdca24 and for thyroxine, against UGT1A1 and
the other users of that donor.

Conditional three ways: LXR alpha, NCOA1 and both oxysterols start
at zero, so the basal UGT1A3 supply is unchanged by default. The
element is 0.1% of the 1 U background locus weight, as for ABCA1.
Compare an oxysterol pulse at matched LXR alpha with 0 or 0.5 U
NCOA1. NCoR on the unliganded gene, LXR beta and RXR beta are not
assigned. Total hepatocyte RXRB (PMID 35579278, EV2 Tab3 row 3974,
2.54e4 copies per cell) does not set a nuclear partner amount here.

Count one element and one LXR alpha in each occupied state and one
NCOA1 in the coactivated state. UGT1A3 keeps its one supply and one
loss. Implemented and parsed only, not run.
"""
from cellmodel import (
    Component, Flow, Quantity, Stock, T, U, control, cycle, form, parameter, reads_amount, reads_flow,
    spend,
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
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class LxrElement(PromoterBinding):
    source = (
        "PMID 16871576. One LXR alpha, with implicit RXR, per element. "
        "Borrow the open-dependent 1/(U T) capture and 2 T residence."
    )


class LigandedCoactivation(Component):
    source = (
        "PMID 16871576 for the SRC-1 contact. Assume one NCOA1 per "
        "occupied element, the 1/(U T) capture and 2 T residence used "
        "for PPARA coactivation, and capture in proportion to agonist "
        "occupancy with an assumed 1 U half response. The summed sterols "
        "are a proxy for nuclear agonist. Their relative potency is unknown."
    )
    reader: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(rate=association * reader * free * (first + second) / (half + first + second),
                 per_cycle=[spend(1, reader), spend(1, free), form(1, bound)], publish_extent=True)
    detach = cycle(rate=release * bound,
                   per_cycle=[spend(1, bound), form(1, reader), form(1, free)])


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


vacant, bound, active = sites = tuple(cell.stock(nucleus, key, U) for key in (
    "ugt1a3_lxre", "ugt1a3_lxr_rxr", "ugt1a3_lxr_rxr_ncoa1",
))
message = cell.stock(cytosol, "ugt1a3_induced_message", U)
inactive = cell.stock(cytosol, "ugt1a3_inactive_message", U)
# The one owner of UGT1A3 supply stays in l08_thyroxine.
supply, = (p for p in conj.parts if isinstance(p, pt.Synthesis) and p.protein.key == conj.ugt.key)
# LXR alpha and NCOA1 each have one policy with their owners. The
# occupied element is drawn by receptor release and by coactivation,
# so its policy is here. The other two states have one drawing step.
parts: tuple[Component, ...] = (
    LxrElement(free=lxr, vacant=vacant, bound=bound, opened=ac.opened,
               closed=ac.closed).named("l07b_ugt1a3_lxr_binding"),
    Access(pool=bound).named("l07b_ugt1a3_lxr_access"),
    LigandedCoactivation(reader=ncoa1, free=bound, bound=active, first=sterol24,
                         second=sterol25).named("l07b_ugt1a3_ncoa1_coactivation"),
    Ugt1a3Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                 available=active, message=message).named("l07b_ugt1a3_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l07b_ugt1a3_message_decay"),
    Ugt1a3Delivery(message=message, supply=supply.produce).named("l07b_ugt1a3_induced_delivery"),
)
start: dict[Stock, Quantity] = {
    vacant: 0.001 * U, bound: 0 * U, active: 0 * U, message: 0 * U, inactive: 0 * U,
}
