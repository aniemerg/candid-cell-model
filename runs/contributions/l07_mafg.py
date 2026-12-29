"""An alternative small Maf partner at the finite NQO1 element.

O15525. PMID 22965115 supports Nrf2-MafG occupancy around Nqo1
in mouse cells. Extrapolate to a permissive human nuclear cohort.
Apply the same CHD6 requirement as the MAFK branch to isolate
partner limitation. Neither paralog-specific acetylation nor a
different promoter strength is assumed. Use a short closed pulse of
available MAFG monomers, excluding preexisting homodimers.

At fixed acetylated NFE2L2 and CHD6 compare a MAFG pulse with none
while MAFK is limiting. Follow induced NQO1 message and downstream
quinol flux through the existing NQO1 supply. Each dimer retains one
NFE2L2 and MAFG. Count both site-bound states toward promoter balance
and only the productive one toward CHD6. No new Pol II weight.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l07_chd6 as n
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


mafg, pair, occupied, induced = (
    cell.stock(nucleus, key, U) for key in
    ("free_mafg", "acetyl_nfe2l2_mafg", "nqo1_nfe2l2_mafg", "nqo1_nfe2l2_mafg_chd6")
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (mafg, pair, occupied, induced)}
parts: tuple[Component, ...] = (
    n.NqoContact(reader=mafg, free=n.acetyl, bound=pair).named("nqo1_mafg_pair"),
    n.NqoSite(free=pair, vacant=n.site, bound=occupied, opened=ac.opened,
              closed=ac.closed).named("nqo1_mafg_site"),
    n.NqoContact(reader=n.chd6, free=occupied, bound=induced).named("nqo1_mafg_chd6"),
    n.NqoOutput(productive=ac.productive, actb=n.tx.actb_available, aldh2=n.tx.aldh2_available,
                available=induced, message=n.message).named("nqo1_mafg_output"),
    # free_mafg is now spent by the AcK-NFE2L2 pairing here and by the
    # competing BACH1 pairing in l06b_bach1_are, so the pool this module
    # owns needs a finite shared allocation. Appended, so the existing
    # instance names keep their indices.
    *(RemodelerAccess(pool=s).named(f"mafg_access_{i}")
      for i, s in enumerate((n.acetyl, pair, occupied, mafg))),
)
