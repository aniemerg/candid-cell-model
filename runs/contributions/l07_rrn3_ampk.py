"""AMPK phosphorylation separates RRN3-Pol I binding from SL1 access.

OPM-P54646-Q9NYV6. PMID 19815529 reports impaired SL1 interaction
after TIF-IA Ser635 phosphorylation under energy limitation. Use the
activated alpha2-beta2-gamma1 trimer with rapid nuclear exchange.
The study supports AMPK activity without assigning unique subunits.
Total liver alpha2 copies cannot estimate this active fraction.

Follow one optional RRN3 pulse before phosphatase recovery. At matched
AMP and ATP vary activated trimer and compare SL1 loading and 47S
production. Permit transfer to free or Pol I-associated RRN3 before
docking and assume complete SL1 exclusion after marking. Preserve
existing Pol I affinity. Count one Pol I per marked pair and one
phosphate per modified RRN3, with no transfer to engaged templates.
"""
from cellmodel import Component, Quantity, Stock, U, T
from runs.contributions import l04_rrn3 as r
from runs.contributions.l07_prkaa2_pgc1 import AlphaTwoTransfer, active, amp, atp_c, adp_c
from runs.nuclear_inventory import cell, nucleus


class Rrn3Mark(AlphaTwoTransfer):
    source = "PMID 19815529. Borrow PGC-1alpha 0.4/(U² T) per mark and gamma1 AMP gain."


marked = cell.stock(nucleus, "s635p_rrn3", U)
paired = cell.stock(nucleus, "s635p_rrn3_pol_i", U)
parts: tuple[Component, ...] = (
    *(Rrn3Mark(kinase=active, client=x, marked=y, atp=atp_c, adp=adp_c,
               signal=amp).named(f"rrn3_alpha2_{label}")
      for label, x, y in (("free", r.free, marked), ("pair", r.pair, paired))),
    r.Access(pool=r.free).named("rrn3_free_access"),
    r.CapPartner(cap=r.pol.pol1_free, partner=marked, occupied=paired,
                 association=1 / (U * T)).named("rrn3_s635p_capture"),
)
start: dict[Stock, Quantity] = {marked: 0 * U, paired: 0 * U}
