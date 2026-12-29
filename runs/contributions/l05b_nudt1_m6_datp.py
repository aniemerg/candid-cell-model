"""R-HSA-9731613. NUDT1 on N6-methyl-dATP, the substrate the 2020 work
was about, and the DNA it is kept out of.

l05b_nudt1_m6_atp added the ribonucleotide branch of the same paper and
left this one for its own author; the queue handed it back, so it is
built here on the same measured ratio, reusing that module's hydrolysis
component and the extension component of l05b_nudt1_oxo_datp. Only the
wiring and the constants are new.

Measured. Scaletti et al. 2020, J Biol Chem, PMID 32144205, PMC7152754,
recombinant human MTH1: the specific activity with N6-methyl-dATP is
about twentyfold above unmethylated dATP and about elevenfold above
N6-methyl-ATP, and the authors propose MTH1 acts with ADAL1 to keep
N6-methyl-(d)ATP out of DNA and RNA. This is the branch their title
names, so it carries the anchor of the methylated pair here: it runs at
the 1/T unit-enzyme reference l11_nudt1 uses for 8-oxo-dGTP, with the
ribonucleotide branch at a measured eleventh of that. Assumed: the
anchor itself, and the house 1 U half-saturation, since the paper
reports specific activities and no Km. As in the ribonucleotide module
there is no competitive denominator, for want of that Km, and that is an
error rather than a claim of independence.

What limits it, and what it prevents. The enzyme and, in this cell, the
supplied lesion: methylated deoxynucleotides reach the pool through
salvage of methylated deoxyadenosine, which is not modeled, so the
substrate is an input, as the oxidized substrates are in l11_nudt1.
What the enzyme does not clear is followed into DNA, which is the
paper's own framing: the primosome in l06_primosome can extend an
RNA-primed site with the methylated analog in place of dATP, taking the
site and releasing one pyrophosphate exactly as a correct handoff does.
Unlike the oxidized lesions of the sibling modules this is not a
mispair, so those primers are counted in their own pool and nothing
calls them mutagenic.

Where the material goes. Pyrophosphate returns to the cytosolic pool
l05_dtd1 owns, which l05b_nudt5_atp spends with ADP-ribose. The
monophosphate is kept as a tally: ADAL1's measured substrate in that
work is the ribonucleotide N6-methyl-AMP, which l05b_nudt1_m6_atp hands
to it, and whether it also deaminates the deoxy form was not
established here, so no fate is asserted for this one. That is the gap
to close if evidence turns up, and it is why the two monophosphates are
separate pools.

Implemented and parse-checked only. Not exercised in a run.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l05b_nudt1_m6_atp import MethylAdenylateSanitation
from runs.contributions.l05b_nudt1_oxo_datp import MutagenicExtension
from runs.contributions.l06_primosome import active as pol_alpha, primed
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_nudt1 import enzyme
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MethylatedExtension(MutagenicExtension):
    source = (
        "The same borrowed extension step as in l05b_nudt1_oxo_datp, with "
        "its 1/(U T) rate value and its assumed tenfold discrimination "
        "against the analog, kept identical so the escape routes stay "
        "comparable. PMID 32144205 motivates it: the enzyme's purpose "
        "there is to keep N6-methyl-dATP out of DNA. The difference from "
        "the oxidized lesions is interpretive and is kept in the "
        "accounting: a methylated adenine pairs as adenine does, so this "
        "is an incorporation, not a mispair, and no mutation is implied. "
        "No template sequence, proofreading or repair, as in "
        "l06_primosome; these primers only accumulate."
    )


# Declared and owned here: the methylated deoxynucleotide, its
# monophosphate and the primers carrying it. NUDT1 keeps its owner
# (l11_nudt1), the pyrophosphate l05_dtd1, and the priming sites and
# complex l06_primosome, whose primed pool carries the one policy every
# extension draws under. Two components here draw on the lesion, so it
# carries one policy, owned with it.
substrate, monophosphate, extended = states = tuple(cell.stock(cytosol, name, U) for name in (
    "n6_methyl_datp", "n6_methyl_damp", "hybrid_primers_with_n6_methyl_damp",
))
parts: tuple[Component, ...] = (
    MethylAdenylateSanitation(
        enzyme=enzyme, substrate=substrate, monophosphate=monophosphate, diphosphate=ppi,
        relative=1,
    ).named("l05b_nudt1_m6_datp_hydrolysis"),
    MethylatedExtension(
        primed=primed, available=pol_alpha, damaged=substrate, handed=extended,
        released=ppi,
    ).named("l05b_m6_datp_incorporation"),
    Access(pool=substrate).named("l05b_m6_datp_access"),
)
# Supply the methylated deoxynucleotide with NUDT1 and primed sites, and
# compare NUDT1 raised or lowered: the elevenfold measured preference for
# this form over the ribonucleotide is what decides how much reaches a
# primer. Illustrative: the anchor rate and the discrimination are both
# assumed, so no incorporation frequency is predicted.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
