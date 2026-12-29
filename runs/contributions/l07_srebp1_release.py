"""From SREBF1 translation through Golgi cleavage to LDLR maturation.

R-HSA-1368081, PMIDs 8156598 and 24478315. Borrow sequential cleavage
and site-1 dependence of SCAP return from mammalian cells. Lump C-tail
clearance and rapid retrograde return into the first cut. Track only
the N-terminal equivalent through both cuts. Each arrival returns one
SCAP to l07_srebf1 and yields at most one nuclear activator. Retain both
proteases. High INSIG retention upstream limits both outputs.

PMIDs 8402897 and 9062340. In a permissive SREBP-1a context assign
0.001 U of background weight to LDLR, otherwise leave the template
absent. Assume homodimer action and rapid import, with other promoter
partners sufficient. One translated receptor enters the existing
Golgi linker processing route after implicit ER insertion and traffic.
Compare the GALNT11-dependent first LDL uptake at equal LDL supply.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l07_srebf1 as precursor, transcription as tx, translation as tr
from runs.contributions.l02_galnt11 import bare
from runs.contributions.l03_dystroglycan import golgi_stock
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l11_insig1 import golgi1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class SrebpRelease(Component):
    source = "Assume each cleavage takes 1 T at 1 U active Golgi protease, matching COPII time scale."
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    membrane: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    k1 = parameter(1 / (U * T), nonnegative=True)
    k2 = parameter(1 / (U * T), nonnegative=True)
    sever = cycle(rate=k1 * first * arrived,
                  per_cycle=[move(1, arrived, membrane), form(1, carrier)], publish_extent=True)
    free = cycle(rate=k2 * second * membrane,
                 per_cycle=[move(1, membrane, active)], publish_extent=True)


class LdlrBinding(Component):
    source = "Assume rapid dimerization on capture, 1 T at unit factor and 2 T residence."
    factor: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    k = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=k * factor * factor * site,
                 per_cycle=[spend(2, factor), move(1, site, bound)])
    leave = cycle(rate=off * bound, per_cycle=[form(2, factor), move(1, bound, site)])


s1p = golgi_stock("active_mbtps1")
s2p = golgi_stock("active_mbtps2")
membrane = golgi_stock("site1_cleaved_srebp1")
active = cell.stock(nucleus, "mature_srebp1", U)
site = cell.stock(nucleus, "ldlr_sre", U)
bound = cell.stock(nucleus, "ldlr_srebp1_dimer", U)
message = cell.stock(cytosol, "ldlr_mrna", U)
inactive = cell.stock(cytosol, "inactive_ldlr_mrna", U)
engaged = cell.stock(cytosol, "ldlr_ribosomes", U)
parts: tuple[Component, ...] = (
    *(synthesis(p, 0.1 * U / T, source="Assume effective supply maintaining 1 U active protease.")
      for p in (s1p, s2p)),
    *(degradation(p, 0.1 / T, source="Assume 10 T lifetime, slower than cargo passage.")
      for p in (s1p, s2p)),
    SrebpRelease(first=s1p, second=s2p, arrived=golgi1, membrane=membrane,
                 active=active, carrier=precursor.scap),
    degradation(active, 0.25 / T, source="Borrow DBP 4 T free nuclear lifetime."),
    RemodelerAccess(pool=active).named("mature_srebp1_access"),
    LdlrBinding(factor=active, site=site, bound=bound),
    MNTTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=bound, message=message).named("ldlr_from_srebp1"),
    tr.MessageDecay(message=message, inactive=inactive).named("ldlr_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=bare).named("translate_ldlr"),
)
start: dict[Stock, Quantity] = {
    s1p: 1 * U, s2p: 1 * U, membrane: 0 * U, active: 0 * U, site: 0 * U, bound: 0 * U,
    message: 0 * U, inactive: 0 * U, engaged: 0 * U,
}
