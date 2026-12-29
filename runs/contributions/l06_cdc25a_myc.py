"""R-HSA-8932400, MYC:MAX binds the CDC25A gene. P30304 CDC25A already
exists in l05_cdc25a with a fixed basal supply of 0.1 U/T; this makes
part of that supply conditional on MYC:MAX occupancy of a CDC25A
element.

The free partner that becomes limiting is the MYC-family:MAX dimer of
l05_mir93_locus, one per occupied element. Competing reactions that see
it: MIR9-3 occupancy there, the NCL intron element (l07_ncl_myc) and
the ODC1 E-box (l07_max_odc1), and through dimer formation the free MAX
pool shared with MNT (l04_mnt). Downstream, more active CDC25A speeds
the recovery of cyclin E1-CDK2 from WEE1 Tyr15 inhibition in l05_cdc25a
and feeds the cyclin A routes of l10_cdc25a_ccna and l10_pkmyt1_ccna.

Supported: Cdc25A is a c-Myc target induced through E-box elements.
Assumed, and the replaceable part of this module: the size of the
induction, written as up to a twofold increase on the existing supply
at saturating message. The existing supply keeps its single owner and
absorbs transcription-independent steps; no second producer is added.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, parameter, reads_amount, reads_flow
from runs import accessibility as ac
from runs.contributions import l05_cdc25a as cdc, transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l05_mir93_locus import dimer
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import Synthesis


class ElementOccupancy(NucleosomeContact):
    source = (
        "PMID 8700224 (Galaktionov 1996, Nature; rodent and human "
        "cells) Cdc25A is a transcriptional target of c-Myc, induced "
        "through its promoter. Reactome R-HSA-8932400 lists MAX in the "
        "bound complex. No occupancy or rate is reported. Borrowed: "
        "1/(U T) binding and 2 T residence from the shared reader "
        "class, one dimer per element, and the accessibility gate of "
        "the other elements of this cell. Assumed: one effective "
        "element, and MYC standing for the family pool as elsewhere."
    )


class InducedTranscript(MNTTemplate):
    source = "Borrow Pol II completion per occupied element with rapid export."


class SupplyInduction(Component):
    source = (
        "No measured induction ratio or message half-life for CDC25A "
        "is used. Assumed: the basal 0.1 U/T of l05_cdc25a already "
        "covers an unstimulated cell, and occupancy adds up to as much "
        "again, with half of that at 0.02 U message. The 0.02 U half "
        "point is set to the message this element sustains at about "
        "half occupancy under the borrowed Pol II weight, so the "
        "comparison spans the usable range. Replace both with a "
        "measured induction. This control is the only effect on the "
        "CDC25A pool; the supply itself keeps its owner."
    )
    message: Stock = reads_amount(U)
    supply: Flow = reads_flow(U / T)
    half = parameter(0.02 * U, within=(0.001, 1000))
    induce = control(target=supply,
                     replace=supply.baseline * (1 + message / (half + message)))


# Owned here: the CDC25A element, its two states and the induced message.
# The MYC-family:MAX dimer keeps its owner (l05_mir93_locus); its one
# policy is added there with this change, since three contributions now
# spend it. Active CDC25A keeps its owner and its basal supply.
vacant = cell.stock(nucleus, "cdc25a_ebox", U)
occupied = cell.stock(nucleus, "cdc25a_ebox_myc_max", U)
message = cell.stock(nucleus, "cdc25a_induced_rna", U)
inactive = cell.stock(nucleus, "cdc25a_inactive_rna", U)
supply = next(p for p in cdc.parts
              if isinstance(p, Synthesis) and p.protein.key == cdc.active.key)
parts: tuple[Component, ...] = (
    ElementOccupancy(reader=dimer, free=vacant, bound=occupied).named("l06_cdc25a_myc_occupancy"),
    RemodelerAccess(pool=vacant).named("l06_cdc25a_ebox_access"),
    InducedTranscript(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                      available=occupied, message=message).named("l06_cdc25a_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l06_cdc25a_decay"),
    SupplyInduction(message=message, supply=supply.produce).named("l06_cdc25a_supply_induction"),
)
# Offer 0.001 U receptive elements, as for the other elements of this cell.
start: dict[Stock, Quantity] = {vacant: 0.001 * U, occupied: 0 * U, message: 0 * U, inactive: 0 * U}
