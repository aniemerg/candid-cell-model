"""R-HSA-9825747. CREBBP acetylates K21 and K30 of both HINT1
chains. PMID 32636443 supports weaker MITF association after
acetylation in human cell lines. Transfer only that direction to the
optional melanocyte pulse. Assume equal effective rates for successive
transfers and resolve the two endpoint binding states. Omit intermediate
binding and nuclear return during this short comparison.

R-HSA-9825772. PMID 32636443 supports SIRT1 removal. Assume each
free dimer can step backward at the nuclear H4 rate, with buffered
water, one NAD to nicotinamide and O-acetyl-ADP-ribose per reversal.
Compare MITF retention and histone access at fixed HINT1 and varying
NAD. No conversion of total hepatocyte HINT1 into nuclear dimers.

At positive import compare MITF access to PMEL and cytosolic AMP
production with limited versus abundant donor. Each nuclear dimer
accounts for two l07_hint1 catalytic sites. Count four acetyl-CoA
to CoA transfers per fully marked pair, with marks retained on binding.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l05_mitf as mitf
from runs.contributions import l07_sirt1 as sirt
from runs.contributions.l07_hint1 import enzyme
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class HintImport(Component):
    source = "Assume a dimer with two active sites. Optional 0.1/T import hazard matching loss."
    sites: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    transit = parameter(0 / T, nonnegative=True)
    enter = cycle(rate=transit * sites / 2,
                  per_cycle=[spend(2, sites), form(1, nuclear)], publish_extent=True)


class HintRetention(Component):
    source = "Assume one HINT1 pair per MITF dimer, fourfold faster escape if fully acetylated."
    pair: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=binding * factor * pair,
                 per_cycle=[move(1, pair, bound), spend(1, factor)], publish_extent=True)
    release = cycle(rate=off * bound, per_cycle=[move(1, bound, pair), form(1, factor)])


class HintWriter(mitf.transfer.K18Writing):
    source = "Use shared K18 illustrative scale, one donor per step."


class HintReset(sirt.H4K16Turnover):
    source = "R-HSA-9825772. Borrow 0.5/(U^2 T) per free dimer regardless of mark count."

 /    HintRetention(pair=chain[0]/i
    *(HintReset(enzyme=sirt.sirt1, modified=chain[i], available=chain[i-1], cofactor=sirt.nad,
                released=sirt.nicotinamide, acetyl_product=sirt.acetyl_adpr).named("hint1_reset_" + str(i))
      for i in range(1, 5)),
    *(Access(pool=chain[i]).named("hint1_ac_access_" + str(i)) for i in range(1, 5)),chain = tuple(cell.stock(nucleus, "hint1_dimer_ac_" + str(i), U) for i in range(5))
plain = cell.stock(nucleus, "hint1_mitf", U)
marked = cell.stock(nucleus, "hint1_ac4_mitf", U)
entry = HintImport(sites=enzyme, nuclear=chain[0])
parts: tuple[Component, ...] = (
    entry, Access(pool=enzyme).named("hint1_cytosolic_access"),
    Access(pool=chain[0]).named("hint1_nuclear_access"),
    *(HintWriter(enzyme=mitf.crebbp, acceptor=chain[i], marked=chain[i+1], donor=mitf.transfer.donor,
                 coa=mitf.transfer.coa).named("hint1_transfer_" + str(i)) for i in range(4)),
    HintRetention(pair=chain[0], factor=mitf.free, bound=plain).named("hint1_unmarked"),
    HintRetention(pair=chain[4], factor=mitf.free, bound=marked, off=2 / T).named("hint1_acetylated"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*chain, plain, marked)}
