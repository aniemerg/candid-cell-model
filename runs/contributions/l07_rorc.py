"""R-HSA-9925861. Optional peripheral CLOCK → RORγ1 → BMAL1 feedback.

PMC3458568, RORγ1 promoter reporters in Huh-7 cells and clock gene
binding in mouse liver. Borrow the activation directions for a permissive
hepatic context. Supply 0.001 U RORC promoter weight from background
only in that context. Lump cooperating E-boxes into one productive
CLOCK dimer equivalent and assume coactivator sufficiency. Retain CRY
blockade as a family approximation of the CRY1 reporter effect.

New nuclear RORγ1 competes with RORA at the same ARNTL element.
One receptor per occupied equivalent, with activation partners implicit.
ARNTL completions from these mutually exclusive states enter the same
message pool. Replacing RORA can therefore release p300 while maintaining
transcription. Include each held promoter in its own locus balance.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import l07_arntl as bm, l07_clock as c, transcription as tx, translation as tr
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class RorcBinding(bm.ROREBinding):
    source = "R-HSA-9925861. Borrow DBP promoter encounter and 2 T residence."


class RorcBlock(NucleosomeContact):
    source = "PMC3458568. Borrow l07_clockac CRY occupancy with rapid nuclear access."


class GammaBinding(bm.ROREBinding):
    source = "PMC3458568. Assume equal RORA and RORγ1 access and residence."


class PeripheralOutput(bm.ArntlOutput):
    source = "Assume one unit of productive weight per occupied unblocked locus equivalent."


site = cell.stock(nucleus, "rorc_gamma1_promoter", U)
active = cell.stock(nucleus, "rorc_clock_bmal1", U)
blocked = cell.stock(nucleus, "rorc_clock_bmal1_cry", U)
message = cell.stock(cytosol, "rorc_gamma1_mrna", U)
inactive = cell.stock(cytosol, "inactive_rorc_gamma1_mrna", U)
engaged = cell.stock(cytosol, "rorc_gamma1_ribosomes", U)
rorc = cell.stock(nucleus, "ror_gamma1", U)
bound = cell.stock(nucleus, "arntl_ror_gamma1", U)
parts: tuple[Component, ...] = (
    RorcBinding(free=c.clock_bmal1, vacant=site, bound=active, opened=ac.opened, closed=ac.closed),
    RorcBlock(reader=c.cry, free=active, bound=blocked),
    RemodelerAccess(pool=active).named("rorc_promoter_access"),
    PeripheralOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                     available=active, message=message).named("express_rorc"),
    tr.MessageDecay(message=message, inactive=inactive).named("rorc_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=rorc).named("translate_rorc"),
    degradation(rorc, 0.25 / T, source="Assume rapid arrival and 4 T mean lifetime as for DBP."),
    RemodelerAccess(pool=rorc).named("ror_gamma1_access"),
    GammaBinding(free=rorc, vacant=bm.vacant, bound=bound, opened=ac.opened, closed=ac.closed),
    PeripheralOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                     available=bound, message=bm.message).named("arntl_from_rorc"),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (site, active, blocked, message, inactive, engaged, rorc, bound)
}
