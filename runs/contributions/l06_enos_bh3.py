"""R-HSA-1497824, BH4 is oxidised to the BH3 radical during the eNOS
catalytic cycle. l06_bh4_ascorbate added that radical and its two
fates, with cytosolic superoxide standing in as the oxidant. This adds
the producer the event names: the coupled eNOS dimer itself, which
takes one electron from its pterin on each turn of the cycle.

What limits the step: the coupled NOS3 dimer of l07_klf2, which KLF2
transcription, free BH4 capture and dimer pairing set, together with
the same calcium, arginine, NADPH and oxygen the NO reaction consumes,
so the radical appears only while the enzyme is actually turning over.
How that changes the next use of the product: each radical is one BH4
less for PterinCapture to commit to a new NOS3 chain, so NO output
falls unless ascorbate hands the electron back (l06_bh4_ascorbate);
without it, two radicals leave one quinonoid dihydrobiopterin for QDPR
to reduce at the cost of NADH. This is the loop that makes eNOS
sensitive to its own cofactor supply.

The pterin bound inside the dimer is not a separate stock in this cell:
l07_klf2 commits BH4 into the loaded chain and carries it into the
dimer without resolving its redox state. So the free pool stands for
the pterin that cycles, which is the approximation here and the part
to replace when an enzyme-bound pterin state exists. No uncoupled
superoxide production by pterin-free eNOS is added, and that absence
is a gap, not a zero.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions import l11_nos1 as nos
from runs.contributions.l05_spr import bh4
from runs.contributions.l06_bh4_ascorbate import radical
from runs.contributions.l07_klf2 import active


class CatalyticPterinOxidation(Component):
    source = (
        "PMID 15476407 (the event's reference, as recalled and not "
        "re-read here) places a one-electron oxidation of BH4 to the "
        "BH3 radical within the eNOS cycle, with the radical "
        "re-reduced rather than lost when a reductant is present. No "
        "rate is taken from it. Borrowed: the l11_nos1 and l07_klf2 "
        "coupled-turnover law, the same 1 U calcium midpoint and "
        "cosubstrate reads, so this tracks the NO reaction rather "
        "than running on its own. Assumed: one pterin oxidation per "
        "ten NO-forming turns, written as a tenth of that rate, and "
        "the cosubstrates are read, not debited again, since the "
        "synthase in l07_klf2 already charges them for the same "
        "turnover. Both are replaceable. The enzyme is retained."
    )
    enzyme: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    arg: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    o2: Stock = reads_amount(U)
    cofactor: Stock = reads_amount(U)
    radical: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    activity = parameter(0.05 / (U * U * U * T), nonnegative=True)
    oxidize = cycle(
        rate=activity * enzyme * arg * reduced * o2 * ca / (half + ca) * cofactor / (half + cofactor),
        per_cycle=[move(1, cofactor, radical)],
        publish_extent=True,
    )


# No new stock. The coupled dimer keeps its owner (l07_klf2) with its
# nos3_access policies, free BH4 keeps l05_spr, and the radical keeps
# l06_bh4_ascorbate with the policy there.
parts: tuple[Component, ...] = (
    CatalyticPterinOxidation(enzyme=active, ca=nos.calcium, arg=nos.arginine, reduced=nos.nadph,
                             o2=nos.oxygen, cofactor=bh4,
                             radical=radical).named("l06_enos_catalytic_pterin_oxidation"),
)
start: dict[Stock, Quantity] = {}
