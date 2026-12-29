"""A finite BHLHE40 promoter feeds DEC1 competition with CLOCK.

R-HSA-5663170 and PMID 14672706. Collapse three reporter E-boxes to
one effective responsive promoter. Select S90-BMAL1:T451,T461-CLOCK
from the shared competent pool. Assume mutually exclusive occupation
by one activator or one DEC1 homodimer, rapid RNA export and nuclear
delivery. Restrict to the DEC branch of negative feedback. No direct
PER/CRY recruitment or inference of oscillation period.

Supply 0.001 U promoter from residual Pol II weight and compare
absence and presence of 0.1 U initial DEC1 at fixed active CLOCK.
Follow message, ribosome demand and available CLOCK for PER output.
One copy of the promoter is free, active or blocked. Each free or
bound DEC1 dimer counts twice toward translated chain total. Only
unbound chains undergo effective loss.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_clock import clock_bmal1
from runs.contributions.l07_e47 import E47Pairing
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class DecBinding(PromoterBinding):
    source = "PMID 14672706. Assume 1/(U T) accessible encounter and 2 T dwell for both competitors."


class DecOutput(MNTTemplate):
    source = "PMID 14672706. Borrow one message per weighted productive completion."


class DecPairing(E47Pairing):
    source = "Borrow E47 1/(U T) pairing and 2 T residence for DEC1."


vacant, active, blocked, chain, dimer = (
    cell.stock(nucleus, "bhlhe40_" + key, U)
    for key in ("vacant", "clock_bmal1", "dec1_blocked", "chain", "homodimer")
)
message, inactive, engaged = (
    cell.stock(cytosol, "bhlhe40_" + key, U) for key in ("mrna", "inactive_mrna", "ribosomes")
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (vacant, active, blocked, chain, dimer, message, inactive, engaged)
}
parts: tuple[Component, ...] = (
    *(DecBinding(free=x, vacant=vacant, bound=y, opened=ac.opened, closed=ac.closed).named(name)
      for x, y, name in ((clock_bmal1, active, "dec1_activate"), (dimer, blocked, "dec1_block"))),
    DecOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
              available=active, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("dec1_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=chain).named("translate_dec1"),
    DecPairing(chain=chain, dimer=dimer),
    *(RemodelerAccess(pool=s).named(f"dec1_access_{i}") for i, s in enumerate((chain, dimer, vacant))),
    pt.degradation(chain, 0.25 / T, source="Borrow PER and CRY 4 T mean free lifetime."),
)
