"""Q9HAW0. Assemble type 3 TFIIIB for U6 and RNase P RNA.

PMID 28743884 and PMC134731 support human U6 TBP-BRF2-BDP1 and
cooperative SNAPc loading. Assume rapid nuclear arrival of available
TBP on BRF2 capture. For bookkeeping load TFIIIB before SNAPc and
retain it during SNAPc exchange and Pol III reuse. Transfer the same
logic to type 3 RPPH1 (PMC12193147). Binding order is illustrative.

Existing unoccupied sites mean SNAPc-free but TFIIIB-ready. Reassign
part of those inputs to bare promoters and vary BRF2 at fixed BDP1.
Follow U6 maturation, RNase P assembly and tRNA template activation.
Count one TBP and BRF2 in each dimer, primed or ready promoter and
downstream engaged site. BDP1 enters at readiness and remains there.
No new polymerase or RNA production law.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l04_snapc5 as u6, l06_rpph1 as h1
from runs.contributions.l04_taf11_13 import tbp
from runs.contributions.l07_bdp1 import TfiiibLoading, bdp1
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class BrfContact(BAF45Binding):
    source = "Assume stable free subunits and reversible encounters on the TAF11/13 scale, 1/(U T) and 0.5/T."


class TypeThreeLoading(TfiiibLoading):
    source = "PMID 28743884. Assume BDP1 commitment matches type 2 loading at 1/(U T)."


brf2 = cell.stock(nucleus, "available_brf2", U)
pair = cell.stock(nucleus, "tbp_brf2", U)
start: dict[Stock, Quantity] = {brf2: 0 * U, pair: 0 * U}
parts: tuple[Component, ...] = (
    BrfContact(scaffold=tbp, partner=brf2, assembled=pair).named("brf2_tbp"),
    RemodelerAccess(pool=tbp).named("tbp_import_or_taf"),
    RemodelerAccess(pool=pair).named("tbp_brf2_access"),
)
for label, ready in (("u6", u6.site), ("rpph1", h1.site)):
    bare = cell.stock(nucleus, label + "_before_tfiiib", U)
    primed = cell.stock(nucleus, label + "_tbp_brf2", U)
    start.update({bare: 0 * U, primed: 0 * U})
    parts += (
        BrfContact(scaffold=bare, partner=pair, assembled=primed).named(label + "_brf2_capture"),
        RemodelerAccess(pool=primed).named(label + "_brf2_access"),
        TypeThreeLoading(partial=primed, factor=bdp1, ready=ready).named(label + "_bdp1_loading"),
    )
