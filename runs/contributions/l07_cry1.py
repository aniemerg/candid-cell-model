"""R-HSA-9922989, PMID 18317514 and mouse inference.

Reserve 0.001 of the 0.125 U background CRY allowance in l07_clock.
Apply the same NAMPT deduction to this share. R-HSA-9922994 assigns
two competent BMAL1 dimers and one KMT2A. Assume homotypic CLOCK or
NPAS2 occupancy as for PER2. Mixed pairs remain unresolved. Do not
sequester CREBBP or transfer histone marks on recruitment. Count one
footprint and two dimers in docked and active, plus KMT2A in active.
At equal CLOCK compare 0 and 1 U KMT2A with NPAS2 available. Loading
competes with PER2 and protects tandem sites from BMAL1 acetylation.

Feed the exposed nuclear CRY1 pool of l09_fbxl3 after rapid import.
AMPK priming competes with CRY1 binding to acetylated CLOCK-BMAL1, reducing
the amount available for feedback. PMID 25228643 supports CRY blockade.
"""
from cellmodel import Component, Quantity, Stock, U, external, flow
from runs import accessibility as ac
from runs.contributions import l07_dbp as db, transcription as tx, translation as tr
from runs.contributions.l04_bmal1 import allocation
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_npas2 import pair
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_per2 import TandemBinding
from runs.contributions.l09_fbxl3 import client
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Cry1Message(MNTTemplate):
    source = "R-HSA-9922989. Borrow DBP completion weight net of NAMPT allocation."
    transcribe = flow(
        source=external("implicit_nucleotides"), target=MNTTemplate.message,
        rate=(1 - allocation.fraction) * ac.elongation.turnover * MNTTemplate.productive
        * MNTTemplate.available / (MNTTemplate.actb + MNTTemplate.aldh2 + 1 * U),
        publish_total=True,
    )


class Cry1Block(BAF45Binding):
    source = "Assume 1/(U T) association and 2 T residence, as for CRY shielding."


site = cell.stock(nucleus, "cry1_promoter", U)
blocked = cell.stock(nucleus, "cry1_blocked_clock_bmal1_k538ac", U)
message = cell.stock(cytosol, "cry1_mrna", U)
inactive = cell.stock(cytosol, "inactive_cry1_mrna", U)
engaged = cell.stock(cytosol, "cry1_ribosomes", U)
start: dict[Stock, Quantity] = {
    site: 0.001 * U, blocked: 0 * U, message: 0 * U, inactive: 0 * U, engaged: 0 * U,
}


class Cry1Loading(BAF45Binding):
    source = "R-HSA-9922994. Assume KMT2A capture at 1/(U T) and 2 T residence."


def arm(name: str, factor: Stock, docked: Stock) -> tuple[Component, ...]:
    # Retain the promoter-specific dimer handle for acetylation.
    active = cell.stock(nucleus, name + "_kmt2a", U)
    start.update({docked: 0 * U, active: 0 * U})
    return (
        TandemBinding(dimer=factor, site=site, docked=docked).named(name + "_bind"),
        RemodelerAccess(pool=docked).named(name + "_access"),
        Cry1Loading(scaffold=docked, partner=db.kmt2a, assembled=active).named(name + "_load"),
        Cry1Message(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                    available=active, message=message).named(name + "_expression"),
    )


clock_docked = cell.stock(nucleus, "cry1_clock_docked", U)
npas_docked = cell.stock(nucleus, "cry1_npas2_docked", U)
parts: tuple[Component, ...] = (
    *arm("cry1_clock", db.clock_bmal1, clock_docked), *arm("cry1_npas2", pair, npas_docked),
    RemodelerAccess(pool=site).named("cry1_promoter_access"),
    tr.MessageDecay(message=message, inactive=inactive).named("cry1_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=client).named("translate_cry1"),
    RemodelerAccess(pool=client).named("exposed_cry1_access"),
)
