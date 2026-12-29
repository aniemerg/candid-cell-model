"""R-HSA-9731228. NUDT1 on 8-oxo-dATP: the second lesion the same dATP
can carry, with its own measured constants.

The fourth and last substrate of this enzyme in the queue's set.
l11_nudt1 owns active cytosolic NUDT1 and runs 8-oxo-dGTP and 8-oxo-GTP;
l05b_nudt1_oxo_atp added 2-oxo-ATP with a peroxide-driven source for the
lesion, and l05b_nudt1_oxo_datp added 2-oxo-dATP and followed what
escapes into a primer. This branch is the C8 lesion on the same
deoxyadenylate, so the two dATP lesions now compete for one precursor
and one oxidant, and all four oxidized nucleotides compete for the
enzyme here.

Measured. Fujikawa, Yakushiji, Nakabeppu, Fujii, Kamiya and Kasai 1999,
J Biol Chem 274:18201-5, doi:10.1074/jbc.274.26.18201: hMTH1 hydrolyzes
both oxidized forms of dATP, with 8-OH-dATP about as efficient as
8-OH-dGTP. The constants, as tabulated beside the others in Table 2 of
PMID 11139615: Km 13.9 micromolar, kcat 10.8 per second, kcat/Km 0.78
per second per micromolar, against 15.2 and 12.3 for 8-OH-dGTP. Mapped
at the 10 micromolar per U convention this family uses here: 1.39 U, and
0.88 of the l11_nudt1 deoxy turnover, which stands for kcat 12.3.

Reuse rather than repetition. The lesion comes from the oxidation
component of l05b_nudt1_oxo_atp and the escape route from the
misincorporation component of l05b_nudt1_oxo_datp, both unchanged, with
new wiring and this branch's own measured constants. Only the hydrolysis
needed its own class, because it is the one that sees four competitors.

What limits it, and what another component sees. The same two things as
the sibling branches: the oxidative input, since the lesion is made from
the cytosolic dATP pool l02_rrm1 owns and one peroxide equivalent from
l05_catalase, with PRDX1 competing for that peroxide; and the enzyme's
other substrates, all four of which enter the denominator at their own
measured Km. Spending dATP relieves the allosteric suppression of
ribonucleotide reductase in l05_rnr_gdp and leaves less for the
primosome handoff in l06_primosome. The pyrophosphate returns to the
cytosolic pool l05_dtd1 owns, which l05b_nudt5_atp can spend with
ADP-ribose to rebuild ATP, and the 8-oxo-dAMP is a terminal tally, not
returned to the deoxyadenylate inventory.

Found and deliberately not modeled. The same 1999 work reports that
2-OH-dADP and 8-OH-dGDP competitively inhibit these hydrolase
activities, so the oxidized diphosphates are a real regulator of this
step. No inhibition constant was available here, and the cell has a
cytosolic dADP pool but no oxidized diphosphate, so adding it would
stack an assumed Ki on an already assumed lesion rate. It is the next
thing to add, not an omission by oversight. The one-sided competition
noted in the sibling modules holds here too: this branch sees the other
three substrates, and they do not see it, because mutual terms would
need reciprocal imports.

Implemented and parse-checked only. Not exercised in a run.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_rrm1 import datp
from runs.contributions.l05_catalase import cytosolic as peroxide
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l05b_nudt1_oxo_atp import AdenylateOxidation, damaged as oxo_atp
from runs.contributions.l05b_nudt1_oxo_datp import (
    MutagenicExtension, damaged as oxo2_datp,
)
from runs.contributions.l06_primosome import active as pol_alpha, primed
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_nudt1 import deoxy as oxo_dgtp, enzyme, ribo as oxo_gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Oxo8DeoxyadenylateSanitation(Component):
    source = (
        "PMID 11139615 Table 2 with the dATP rows from Fujikawa et al. "
        "1999 J Biol Chem 274:18201-5, recombinant human MTH1. Measured: "
        "Km 13.9 micromolar and kcat 10.8 per second for 8-OH-dATP, with "
        "8.3 and 13.9 for 2-OH-dATP, 4.3 and 4.7 for 2-OH-rATP, 15.2 and "
        "12.3 for 8-OH-dGTP and 55 and 2.6 for 8-OH-rGTP. Mapped at 10 "
        "micromolar per U: 1.39, 0.83, 0.43, 1.52 and 5.5 U, with the "
        "l11_nudt1 deoxy turnover of 1/T as the kcat 12.3 reference, so "
        "this branch takes 0.88 of it. Assumed: competitive sharing of "
        "one site, each competitor divided by its own Km, and an enzyme "
        "read and retained rather than occupied, as in l11_nudt1, so no "
        "enzyme-substrate complex is counted. The denominator cannot "
        "vanish: this Km is positive. Water, protons and magnesium "
        "buffered. One monophosphate and one pyrophosphate per turnover."
    )
    enzyme: Stock = reads_amount(U)
    damaged: Stock = reads_amount(U)
    other_two_deoxy: Stock = reads_amount(U)
    other_two_ribo: Stock = reads_amount(U)
    other_eight_deoxy: Stock = reads_amount(U)
    other_eight_ribo: Stock = reads_amount(U)
    monophosphate: Stock = reads_amount(U)
    diphosphate: Stock = reads_amount(U)
    capacity = parameter(1 / T, nonnegative=True)
    relative = parameter(0.88, nonnegative=True)
    half = parameter(1.39 * U, within=(0.001, 1000))
    two_deoxy_half = parameter(0.83 * U, within=(0.001, 1000))
    two_ribo_half = parameter(0.43 * U, within=(0.001, 1000))
    eight_deoxy_half = parameter(1.52 * U, within=(0.001, 1000))
    eight_ribo_half = parameter(5.5 * U, within=(0.001, 1000))
    hydrolyze = cycle(
        rate=relative * capacity * enzyme * damaged / (
            half * (
                1 + other_two_deoxy / two_deoxy_half + other_two_ribo / two_ribo_half
                + other_eight_deoxy / eight_deoxy_half
                + other_eight_ribo / eight_ribo_half
            ) + damaged
        ),
        per_cycle=[spend(1, damaged), form(1, monophosphate), form(1, diphosphate)],
        publish_extent=True,
    )


# Declared and owned here: this lesion, its monophosphate and the primers
# that carry it, kept apart from the 2-oxo primers so the two mutagenic
# routes stay separable. Everything else keeps its owner: the enzyme and
# the 8-oxo guanine substrates l11_nudt1, the 2-oxo substrates the two
# sibling modules, dATP l02_rrm1, the peroxide l05_catalase, the
# pyrophosphate l05_dtd1, and the priming sites and complex l06_primosome,
# whose primed pool carries the one policy both extensions draw under.
# Two components here draw on this lesion, so it carries one policy.
damaged, monophosphate, mutagenic = states = tuple(cell.stock(cytosol, name, U) for name in (
    "oxo8_datp", "oxo8_damp", "hybrid_primers_with_oxo8_damp",
))
parts: tuple[Component, ...] = (
    AdenylateOxidation(nucleotide=datp, oxidant=peroxide, damaged=damaged,
                       ).named("l05b_datp_eight_hydroxylation"),
    Oxo8DeoxyadenylateSanitation(
        enzyme=enzyme, damaged=damaged, other_two_deoxy=oxo2_datp, other_two_ribo=oxo_atp,
        other_eight_deoxy=oxo_dgtp, other_eight_ribo=oxo_gtp,
        monophosphate=monophosphate, diphosphate=ppi,
    ).named("l05b_nudt1_oxo8_datp_hydrolysis"),
    MutagenicExtension(
        primed=primed, available=pol_alpha, damaged=damaged, handed=mutagenic,
        released=ppi,
    ).named("l05b_oxo8_datp_misincorporation"),
    Access(pool=damaged).named("l05b_oxo8_datp_access"),
)
# With one oxidative input the two dATP lesions now form side by side at
# equal assumed rates, so compare their sanitization and their primers at
# matched NUDT1: the measured constants, not the damage step, are what
# separate them. Illustrative only, since the lesion rate and the
# polymerase discrimination remain assumed.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
