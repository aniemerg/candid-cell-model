"""PMID 34351390. Human erythroid promoter binding and lower
alpha-globin expression after MAZ depletion in K562 support a
MAZ-dependent fraction. Reserve 0.001 U background locus weight
when supplied. Other erythroid regulators permissive. Pool HBA
paralogs. Assume processing and export included in template arrival.

Borrow 200 to 80 A from R-HSA-430021 and l04_pan2. Model a
further illustrative POP2 trim to 24 A before PABPC4 stabilization.
Incoming tail supplied implicitly with transcript. Count 176 AMP
released per completed passage. Compare matched MAZ inputs with
varying PABPC4 for free ribosomes and globin. Count one message
across all tail states, including inactive and bound forms.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import l04_pan2 as tail, l04_pabpc4 as globin, transcription as tx, translation as tr
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l04_mnt import MNTTemplate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class GlobinTail(Component):
    source = "Assume 2 T mean delay per step at unit enzyme, as for ALDH2. Water buffered."
    pan: Stock = reads_amount(U)
    pop: Stock = reads_amount(U)
    long: Stock = reads_amount(U)
    middle: Stock = reads_amount(U)
    short: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    trim = parameter(0.5 / (U * T), nonnegative=True)
    early = cycle(rate=trim * pan * long, per_cycle=[move(1, long, middle), form(120, amp)])
    late = cycle(rate=trim * pop * middle, per_cycle=[move(1, middle, short), form(56, amp)])


maz, site, bound = (cell.stock(nucleus, name, U) for name in ("free_maz", "hba_promoter", "hba_maz"))
long, middle, first, second = (
    cell.stock(cytosol, "alpha_globin_" + name, U) for name in ("200a", "80a", "200a_busy", "80a_busy")
)
parts: tuple[Component, ...] = (
    # Match accessible MAZ recruitment to the AFP example, 1 T unit capture and 2 T dwell.
    PromoterBinding(free=maz, vacant=site, bound=bound, opened=ac.opened, closed=ac.closed).named("hba_maz"),
    MNTTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=bound, message=long).named("hba_transcription"),
    GlobinTail(pan=tail.active, pop=tail.pop2, long=long, middle=middle, short=globin.message, amp=tail.products.amp),
    *(tr.Translation(message=msg, free=tr.free, engaged=busy, product=globin.product).named(name)
      for msg, busy, name in ((long, first, "hba_200a"), (middle, second, "hba_80a"))),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (maz, site, bound, long, middle, first, second)}
