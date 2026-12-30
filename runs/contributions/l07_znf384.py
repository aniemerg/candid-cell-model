"""A CIZ-responsive MMP1 promoter feeds the existing plasmin substrate.

Q8TF68. PMC85348 supports CIZ-dependent activation of a human
MMP1 promoter reporter with direct DNA recognition. Choose that
target in a permissive fibroblast context, transferring rodent
factor behavior to ZNF384 as a hypothesis. No requirement for
direct p130Cas binding. Model only the induced fraction, assuming
rapid export and ER targeting. Keep folding and Golgi maturation
permissive without releasing active protease during secretion.

At matched 0.001 U promoter, COPII and plasmin compare nuclear
ZNF384 pulses. Follow ER channel demand, proMMP1 arrival and competing
proMMP3 processing. Count one site per occupied factor, one signal
per chain inserted and one proenzyme retained throughout transit.
Existing extracellular components own activation and collagen use.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l05_preprogip as sec, l11_copii as coat, transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l06_prommp1 import precursor
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class CizOutput(MNTTemplate):
    source = "PMC85348. Borrow TCF20 stromelysin Pol II weight per occupied site."


factor, site, bound = (cell.stock(nucleus, k, U) for k in ("free_znf384", "mmp1_site", "mmp1_znf384"))
message, inactive, busy, cargo, held, signal, er, loaded, outbound, golgi = states = tuple(
    cell.stock(cytosol, "prommp1_" + k, U) for k in (
        "mrna", "inactive", "busy", "targeted", "sec61", "signal", "er", "copii", "outbound", "golgi",
    )
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (factor, site, bound, *states)}
parts: tuple[Component, ...] = (
    pt.synthesis(factor, 0 * U / T, source="Optional nuclear ZNF384 input."),
    pt.degradation(factor, 0.1 / T, source="Assume free lifetime 10 T."),
    RemodelerAccess(pool=factor).named("znf384_access"),
    PromoterBinding(free=factor, vacant=site, bound=bound, opened=ac.opened, closed=ac.closed).named("mmp1_ciz"),
    CizOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available, available=bound, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("prommp1_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=cargo).named("translate_prommp1"),
    sec.GipSignalRemoval(cargo=cargo, channel=sec.site, occupied=held, enzyme=sec.active,
                         processed=er, signal=signal).named("prommp1_entry"),
    coat.Budding(cargo=er, capacity=coat.free, loaded=loaded, outbound=outbound, arrived=golgi).named("prommp1_bud"),
    coat.SurfaceDelivery(arrived=golgi, exposed=precursor).named("prommp1_secrete"),
)


from runs.protein_lifetimes import lifetime as measured_lifetime

life_znf384 = measured_lifetime("ZNF384", factor)
parts = life_znf384.renew(parts)
start.update(life_znf384.start)
