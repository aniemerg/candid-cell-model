"""R-HSA-5082356. Feedback from nuclear HSF1 to DNAJB1 recovery.

PMID 9545528 reports HSF1 binding and heat-responsive human Hsp40
promoter activity. Treat the full response element as one effective
trimer footprint. Compare 0.001 U accessible locus to zero at equal
HSF1 release and nuclear HSPA8. Induction can increase HSF1 reset
through l02_dnajb1, changing free trimer available for HSPA1A.
Include three HSF1 per occupied promoter and one promoter per complex.

Keep one supply and one free-dimer loss. Protein copies in primary
hepatocytes (PMID 35579278, EV2 Tab3 row 3904, median 303000) do not
specify the nuclear dimer fraction or the inducible pool. Keep the
existing illustrative 1 U basal dimer and count two chains per dimer.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l02_dnajb1 as reset, transcription as tx, translation as tr
from runs.contributions.l07_znf410 import Chd4Site, Chd4Output, MotorDelivery
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class HsfSite(Chd4Site):
    source = "Borrow open-dependent 1/(U T) capture and 2 T residence for active trimer."


class Hsp40Output(Chd4Output):
    source = "Use occupied residual Pol II weight and assume rapid processing and export."


class DimerDelivery(MotorDelivery):
    source = (
        "Lump translation, dimerization and nuclear entry into existing delivery. "
        "Assume 0.001 U message midpoint and at most another 0.05 U dimer/T "
        "matching basal delivery, requiring up to 0.1 U new chains/T."
    )


vacant = cell.stock(nucleus, "dnajb1_hse", U)
occupied = cell.stock(nucleus, "dnajb1_hsf1_trimer", U)
message = cell.stock(cytosol, "dnajb1_induced_message", U)
inactive = cell.stock(cytosol, "dnajb1_inactive_message", U)
supply, = (p for p in reset.parts if isinstance(p, pt.Synthesis) and p.protein.key == reset.helper.key)
parts: tuple[Component, ...] = (
    HsfSite(free=reset.trimer, vacant=vacant, bound=occupied, opened=ac.opened, closed=ac.closed),
    Hsp40Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=occupied, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("dnajb1_message_decay"),
    DimerDelivery(message=message, supply=supply.produce),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (vacant, occupied, message, inactive)}
