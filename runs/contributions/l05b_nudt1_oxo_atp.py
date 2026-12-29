"""R-HSA-2395872. NUDT1 (MTH1) on 2-oxo-ATP: the third substrate of an
enzyme the cell already has, with its measured kinetics and a source for
the lesion.

l11_nudt1 owns active cytosolic NUDT1 and already runs the 8-oxo-dGTP
and 8-oxo-GTP branches from supplied pulses. The event claimed here is
the adenine branch, 2-hydroxy-ATP to 2-hydroxy-AMP and pyrophosphate,
which is a distinct substrate with its own measured constants, and it
had neither a reaction nor a source of substrate in this cell.

Measured. Fujikawa, Kamiya, Yakushiji, Nakabeppu and Kasai 2001,
Nucleic Acids Res 29(2):449-54, doi:10.1093/nar/29.2.449, PMID 11139615,
recombinant human MTH1 at 30 C: 2-OH-rATP Km 4.3 micromolar, kcat 4.7
per second, kcat/Km 1.09 per second per micromolar, the highest affinity
of any substrate reported there. Their Table 2 compares 8-OH-dGTP (Km
15.2 micromolar, kcat 12.3 per second) and 8-OH-rGTP (Km 55 micromolar,
kcat 2.6 per second), the deoxy values carried over from their 1999 JBC
work. Those numbers also support, at an order of magnitude, the
illustrative tenfold ribo-GTP penalty l11_nudt1 assumed: the measured
efficiency ratio there is about sixteenfold.

Rates here are therefore measured rather than borrowed, mapped onto the
existing scales. The 1/T per unit enzyme that l11_nudt1 uses for the
8-oxo-dGTP branch stands for kcat 12.3 per second, so this branch runs
at 0.38 of it, the measured kcat ratio. Half-saturation uses the
measured Km at the 10 micromolar per U mapping l07_nudt5 adopted for
this enzyme family, giving 0.43 U here, 1.52 U for 8-oxo-dGTP and 5.5 U
for 8-oxo-GTP. Nothing maps U to an absolute concentration.

What limits the step, and what another component sees. Two things, and
both are now stocks. First the lesion itself: 2-oxo-ATP only exists if
ATP in the pool is oxidized, so this module debits the shared cytosolic
ATP pool (l10_exchange) and one cytosolic hydrogen peroxide equivalent
(l05_catalase) to make it, which means the damage route competes with
PRDX1 reduction for the same peroxide under that pool's own policy and
is silent with no oxidative input. Second the enzyme's other substrates:
the competitive denominator here includes the 8-oxo-dGTP and 8-oxo-GTP
pools at their measured Km, so this branch slows when they are loaded.
The product pyrophosphate joins the cytosolic pool l05_dtd1 owns, where
LHPP and the pyrophosphatases return phosphate and where
l05b_nudt5_atp consumes it with ADP-ribose to make ATP: sanitizing one
damaged adenylate returns the pyrophosphate that can regenerate an
intact one. The oxidized monophosphate is kept as a terminal tally, as
8-oxo-dGMP is in l11_nudt1; it is not returned to the adenylate
inventory, which is the point of sanitization.

One-sided competition, stated rather than hidden. This branch sees the
other two substrates, but their rate in l11_nudt1 does not see this one.
Making it mutual would mean its component reading a stock declared here,
and the two modules would then import each other, which this project
forbids. The asymmetry is a known approximation: with all three
substrates loaded, the other branches run faster here than they should.

Implemented and parse-checked only. Not exercised in a run.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_catalase import cytosolic as peroxide
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l10_exchange import atp_c
from runs.contributions.l11_nudt1 import deoxy as oxo_dgtp, enzyme, ribo as oxo_gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AdenylateOxidation(Component):
    source = (
        "The substrate of PMID 11139615 is an oxidized ribonucleotide "
        "formed in the cellular pool, so the lesion is made here from "
        "ATP rather than supplied as a pulse. Assumed, and the weakest "
        "number in this module: an effective second-order constant of "
        "0.01/(U T), two orders below the house encounter scale, chosen "
        "only so the route is quiet unless an oxidative input is "
        "supplied. No measured rate of adenine 2-hydroxylation in a "
        "nucleotide pool was found. The proximal oxidant is a hydroxyl "
        "radical formed from peroxide with a transition metal; metal "
        "catalysis and the radical chemistry are lumped into this one "
        "step, which is why one peroxide equivalent is debited per "
        "lesion. Most cytosolic peroxide is reduced instead, by PRDX1 "
        "and the catalase route in l05_catalase, and the split between "
        "those fates follows from the rates, not from any assumption "
        "here. Three phosphate groups and one adenine stay accounted "
        "for, as in l11_nudt1."
    )
    nucleotide: Stock = reads_amount(U)
    oxidant: Stock = reads_amount(U)
    damaged: Stock = reads_amount(U)
    encounter = parameter(0.01 / (U * T), nonnegative=True)
    oxidize = cycle(
        rate=encounter * nucleotide * oxidant,
        per_cycle=[spend(1, nucleotide), spend(1, oxidant), form(1, damaged)],
        publish_extent=True,
    )


class OxoAdenylateSanitation(Component):
    source = (
        "PMID 11139615 Table 2 for every constant below, with R-HSA-2395872 "
        "for the products. Measured: Km 4.3 micromolar for 2-OH-rATP, 15.2 "
        "for 8-OH-dGTP and 55 for 8-OH-rGTP, and kcat 4.7 per second "
        "against 12.3 for 8-OH-dGTP, all with recombinant human MTH1 at "
        "30 C in that assay. Mapped: 10 micromolar per U, the convention "
        "l07_nudt5 used for this family, giving 0.43, 1.52 and 5.5 U; and "
        "the 1/T unit-enzyme turnover of the l11_nudt1 deoxy branch as the "
        "kcat 12.3 reference, so this branch takes 0.38 of it. Assumed: "
        "competitive sharing of one site, which is why the other "
        "substrates appear in the denominator divided by their own Km, and "
        "that the enzyme is read and retained rather than occupied, as in "
        "l11_nudt1, so no enzyme-substrate complex is counted. The "
        "denominator cannot vanish: the 2-oxo-ATP Km is positive. Water, "
        "protons and magnesium buffered, as there. One monophosphate and "
        "one pyrophosphate per turnover."
    )
    enzyme: Stock = reads_amount(U)
    damaged: Stock = reads_amount(U)
    other_deoxy: Stock = reads_amount(U)
    other_ribo: Stock = reads_amount(U)
    monophosphate: Stock = reads_amount(U)
    diphosphate: Stock = reads_amount(U)
    capacity = parameter(1 / T, nonnegative=True)
    relative = parameter(0.38, nonnegative=True)
    half = parameter(0.43 * U, within=(0.001, 1000))
    deoxy_half = parameter(1.52 * U, within=(0.001, 1000))
    ribo_half = parameter(5.5 * U, within=(0.001, 1000))
    hydrolyze = cycle(
        rate=relative * capacity * enzyme * damaged / (
            half * (1 + other_deoxy / deoxy_half + other_ribo / ribo_half) + damaged
        ),
        per_cycle=[spend(1, damaged), form(1, monophosphate), form(1, diphosphate)],
        publish_extent=True,
    )


# Declared and owned here: the lesion and its monophosphate. The enzyme
# and the other two oxidized substrates keep their owner (l11_nudt1,
# which holds the one supply and one loss for active NUDT1), the ATP pool
# l10_exchange, the peroxide l05_catalase and the pyrophosphate l05_dtd1.
# Each pool this draws on already carries one allocation policy in its
# owner's file, so none is added here.
damaged, monophosphate = states = tuple(cell.stock(cytosol, name, U) for name in (
    "oxo_atp", "oxo_amp",
))
parts: tuple[Component, ...] = (
    AdenylateOxidation(nucleotide=atp_c, oxidant=peroxide, damaged=damaged,
                       ).named("l05b_atp_two_hydroxylation"),
    OxoAdenylateSanitation(
        enzyme=enzyme, damaged=damaged, other_deoxy=oxo_dgtp, other_ribo=oxo_gtp,
        monophosphate=monophosphate, diphosphate=ppi,
    ).named("l05b_nudt1_oxo_atp_hydrolysis"),
)
# No lesion and no sanitization without an oxidative input: compare the
# cytosolic peroxide pool loaded or empty at matched ATP and NUDT1, and
# watch the pyrophosphate return against the oxidized monophosphate that
# never comes back. Illustrative: the lesion rate is assumed, so the
# amounts here are not a prediction of oxidative load.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
