"""Alternative DLX2 and MSX1 occupancy feeds the shared ER CGA chain.

Q07687, PMID 23371388 Fig 4. Mouse gonadotrope cell assays with
the human alpha-GSU promoter support competing homeodomain factors.
Use the CGA junctional element, distinct from the GnRHR DARE.
Represent the induced portion only. Assume one factor per occupied
site and no difference in affinity. Fold export into message production
and assume permissive ER folding and glycosylation after signal removal.

In an optional gonadotrope cohort (0.001 U promoter) compare matched
DLX2 with and without MSX1. Follow new alpha partition between LH and
FSH beta and competition for COPII. Include occupied sites in both
factor and promoter balances. Each signal removal returns one channel,
one signal and one alpha. Count alpha through all dimer-bearing states.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l05_preprogip as sec, transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_cga import alpha
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class CgaContact(PromoterBinding):
    source = "PMID 23371388. Borrow open-gated 1/(U T) association and 2 T residence."


class CgaOutput(MNTTemplate):
    source = "Assume MNT completion weight per DLX2-bound JRE."


dlx2, msx1, site, induced, silent = nuclear = tuple(cell.stock(nucleus, k, U) for k in (
    "free_dlx2", "free_msx1", "cga_jre", "cga_dlx2", "cga_msx1",
))
message, inactive, busy, cargo, occupied, signal = cyt = tuple(cell.stock(cytosol, "cga_" + k, U)
    for k in ("mrna", "inactive", "ribosomes", "targeted", "sec61", "signal"))
start: dict[Stock, Quantity] = {x: 0 * U for x in (*nuclear, *cyt)}
parts: tuple[Component, ...] = (
    *(rule for x in (dlx2, msx1) for rule in (
        pt.synthesis(x, 0 * U / T, source="Optional gonadotrope factor pulse."),
        pt.degradation(x, 0.1 / T, source="Assume 10 T free lifetime."),
    )),
    *(RemodelerAccess(pool=x).named(f"cga_jre_access_{i}") for i, x in enumerate((dlx2, msx1, site))),
    CgaContact(free=dlx2, vacant=site, bound=induced, opened=ac.opened, closed=ac.closed).named("cga_dlx2_contact"),
    CgaContact(free=msx1, vacant=site, bound=silent, opened=ac.opened, closed=ac.closed).named("cga_msx1_contact"),
    CgaOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
              available=induced, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("cga_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=cargo).named("translate_cga"),
    sec.GipSignalRemoval(cargo=cargo, channel=sec.site, occupied=occupied, enzyme=sec.active,
                         processed=alpha, signal=signal).named("cga_entry"),
)
