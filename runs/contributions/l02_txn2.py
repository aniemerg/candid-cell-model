"""Q99757. PMC6727865 endothelial Trx2 processing and MPP
association motivate a matrix-destined cohort. Assume successful
processing releases reduced TXN2. Treat intermediate cleavage and
SUMO-dependent regulation as permissive. Compare MPST persulfide
resolution and PRDX3 repair at matched precursor translation. Count
one TXN2 per import or processing complex and both mature redox forms.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import translation as tr, l03_beta_import as transit
from runs.contributions import l03_mpp_beta as processing, l03_p5cs as pam
from runs.contributions.l02_txnrd2 import reduced, oxidized
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class TrxProcessing(processing.BetaProcessing):
    source = (
        "Borrow beta MPP 1/(U T) capture and 1 T residence for "
        "effective maturation. Leader counts all removed material "
        "in one equivalent, including any further trimming."
    )


message, busy, chain, outer = cyt = tuple(cell.stock(cytosol, "txn2_" + name, U) for name in (
    "template", "ribosomes", "precursor", "tom_engaged",
))
ims, inner, bound, incoming, held, leader = mito = tuple(cell.stock(matrix, "txn2_" + name, U) for name in (
    "ims", "pam_engaged", "hspa9_adp", "imported", "mpp_bound", "leader",
))
# PMID 29449567 primary hepatocytes, mean of two total half-lives.
# Borrow l03_mpst 10 min/T scale for both mature redox states.
loss = 0.693147 / (0.5 * (112.617 + 101.765) * 6 * T)
parts: tuple[Component, ...] = (
    tr.Translation(message=message, free=tr.free, engaged=busy, product=chain).named("txn2_translation"),
    transit.TomTransit(pore=transit.free, cargo=chain, engaged=outer, delivered=ims).named("txn2_tom"),
    pam.PamEntry(precursor=ims, free=pam.slots, held=inner).named("txn2_pam"),
    transit.BetaMotor(held=inner, free=pam.slots, motor=pam.motor, complexed=bound,
                      imported=incoming, atp=pam.atp_m, adp=pam.adp_m, pi=pam.phosphate).named("txn2_motor"),
    TrxProcessing(enzyme=processing.mpp, precursor=incoming, occupied=held, mature=reduced, leader=leader),
    Access(pool=oxidized).named("txn2_disulfide_access"),
    degradation(reduced, loss, source="Total TXN2 lifetime proxy for mature dithiol."),
    degradation(oxidized, loss, source="Same lifetime for mature disulfide."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in cyt + mito}
