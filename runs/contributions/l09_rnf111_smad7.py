"""R-HSA-2186785. RNF111 tags nuclear SMAD7, which lifts the brake on TGF-beta.

PMID 14657019 (Koinuma et al. 2003, abstract read): silencing Arkadia, that
is RNF111, represses transcription driven by TGF-beta and BMP and leaves
Smad7 protein piled up, so the authors call it an amplifier of the pathway.
Reactome records the reaction as RNF111 ubiquitinating SMAD7.

l09_rnf111 has the ligase act only on promoter-held SKI, and nuclear SMAD7
of l07_smad7_pai had only two exits: return to the cytosol, and the AXIN1
route of l09_axin1, which tags the cytosolic form and sends it to the
cytosolic proteasome. NEDD4L in l09_nedd4l_smad7 binds the nuclear form
but carries it out to the receptor rather than ending it. Nothing degraded
SMAD7 in the nucleus.

Here the same nuclear RNF111 spends one nuclear donor package from l09_spop
on nuclear SMAD7, and the tagged factor takes a free nuclear proteasome
slot and leaves as peptide equivalents.

How the amount available changes. Nuclear SMAD7 is now split three ways:
export, NEDD4L capture and this. Less of it is left to occupy the SERPINE1
element in place of the SMAD3-SMAD4 trimer, which is the amplification the
paper measures, and less reaches the receptor through the NEDD4L route, so
TGFBR1 stays active longer. Against that, RNF111 is shared with SKI
turnover, so a SMAD7 load slows the removal of that corepressor, and the
nuclear packages and slots are shared with SPOP, KDM2A and the other
nuclear clients. Released partners: the ligase at transfer, the slot at
processing, and the package's ubiquitin goes with the tagged factor.

Not resolved: the SMAD7 lysines, chain linkage, whether RNF111 prefers
free or promoter-bound SMAD7, and the BMP arm of the paper, which runs
through SMAD1 rather than this pool.

Nuclear SMAD7 needs a TGF-beta pulse and the nuclear packages start at
zero, so the default cell is unchanged apart from the standing 0.5 U
RNF111, which has nothing to act on until then. Compare SERPINE1
occupancy, SKI turnover and free nuclear slots as RNF111 varies.
Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l09_turnover as p
from runs.contributions.l07_smad7_pai import local as smad7
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_rnf111 import active as rnf111
from runs.contributions.l09_spop import Tagging, nuclear_donor, nuclear_slots
from runs.nuclear_inventory import cell, nucleus


class Smad7Tagging(Tagging):
    source = (
        "R-HSA-2186785, PMID 14657019 for the ligase and the direction; the "
        "paper reports protein levels and transcription, no rate. Reuse the "
        "l09_spop tagging law unchanged, one nuclear package per factor at "
        "1/(U U T), the same scale the other nuclear RING routes here use, "
        "with chain length pooled into that coefficient. The ligase is read "
        "and kept, as in those routes."
    )


tagged, busy, products = states = tuple(cell.stock(nucleus, key, U) for key in (
    "tagged_nuclear_smad7", "proteasome_nuclear_smad7", "nuclear_smad7_peptide_equivalents",
))
# Nuclear SMAD7 keeps its declaration in l07_smad7_pai, which already
# publishes its one allocation there, RNF111 its supply and loss in
# l09_rnf111, and the nuclear packages and slots theirs in l09_spop. Only
# the three states above are new.
parts: tuple[Component, ...] = (
    Smad7Tagging(ligase=rnf111, donor=nuclear_donor, client=smad7,
                 tagged=tagged).named("l09_rnf111_smad7"),
    Delivery(extracted=tagged, available=nuclear_slots, occupied=busy).named("l09_deliver_nuclear_smad7"),
    p.Process(bound=busy, free=nuclear_slots, products=products).named("l09_process_nuclear_smad7"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
