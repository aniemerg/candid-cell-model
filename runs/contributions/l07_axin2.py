"""CHD8 partitions CTNNB1 promoter occupancy between AXIN2 and NKD2.

R-HSA-9944652 and PMID 18378692 support promoter contact and negative
regulation. Apply the same optional nuclear CTNNB1 response as NKD2.
PMID 9554852 supports conductin in the APC destruction complex. Merge
completed AXIN2 into mobile Axin equivalents. Assume equal access to
LRP6, APC and the existing tankyrase loss route. No separate basal
supply, isoform-specific affinity or direct nuclear CTNNB1 destruction.

Allocate 0.001 U AXIN2 site weight from background Pol II and vary
CHD8 at matched NKD2 sites. Compare Axin capture by APC and LRP6.
Count both occupied sites in nuclear CTNNB1, silent also in CHD8.
Include tagged and retired Axin against initial plus translation.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l06_cdk14 import axin
from runs.contributions.l07_chd8 import BetaTemplate, Chd8Contact, Nkd2Output, beta, chd8
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Axin2Output(Nkd2Output):
    source = "PMID 18378692. Borrow NKD2 per-site weight with rapid RNA processing and export."


vacant, responding, silent = (
    cell.stock(nucleus, f"axin2_{state}", U) for state in ("vacant", "ctnnb1", "ctnnb1_chd8")
)
message, inactive, engaged = (
    cell.stock(cytosol, f"axin2_{state}", U) for state in ("mrna", "inactive_mrna", "ribosomes")
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (vacant, responding, silent, message, inactive, engaged)}
parts: tuple[Component, ...] = (
    BetaTemplate(free=beta, vacant=vacant, bound=responding, opened=ac.opened,
                 closed=ac.closed).named("axin2_beta"),
    Chd8Contact(reader=chd8, free=responding, bound=silent).named("axin2_chd8"),
    RemodelerAccess(pool=responding).named("axin2_response_access"),
    Axin2Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=responding, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("axin2_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=axin).named("translate_axin2"),
)
