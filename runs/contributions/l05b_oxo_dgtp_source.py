"""R-HSA-2395849. The 8-oxo-dGTP hydrolysis itself is already in the
cell, so this gives that lesion a source and a consequence.

l11_nudt1 hydrolyzes 8-oxo-dGTP to 8-oxo-dGMP and pyrophosphate with
active cytosolic NUDT1, at the 1/T unit-enzyme turnover every branch of
this family here is scaled against, and it owns that reaction, the
enzyme and both guanine substrate pools. Nothing is duplicated here.
What was missing is the same thing the three adenine branches needed:
the lesion arrived as a supplied pulse, and nothing happened to the
molecules that escaped the enzyme. Both are added, reusing the
components written for those branches.

Evidence. R-HSA-2395849 rests on the human 8-oxo-dGTPase work its
references cover, including PMID 8226881, the cloning and
characterization of the human enzyme that hydrolyzes 8-oxo-dGTP, a
mutagenic substrate for DNA synthesis. That phrase is the premise of
this module: the enzyme exists because polymerases will use the lesion,
and its incorporation opposite adenine is the mutagenic event in the
MutT and MTH1 literature. Established, not measured here: guanine is the
most readily oxidized of the four bases and 8-oxo-guanine is the
dominant lesion, so the C8 lesion on dGTP forms more readily than the
adenine lesions of the sibling modules.

Assumed, and flagged. The factor is a guess: fivefold the effective
second-order rate used for the adenine lesions, which were themselves
set two orders below the house encounter scale with no measured rate of
nucleotide oxidation behind them. Only the ordering is defensible. The
polymerase discrimination is the tenfold assumed in
l05b_nudt1_oxo_datp, kept here so the mutagenic routes stay comparable,
and no proofreading or repair follows, as in l06_primosome.

What another component sees. The lesion is made from the shared
cytosolic dGTP pool l10_pyruvate owns, under its existing shared draw,
so the nucleoside diphosphate kinase traffic in l10_ndpk_dg and the
allosteric selection in l05_rnr_gdp, where dGTP is one of the effectors,
both feel it, and one cytosolic peroxide equivalent is spent for each
lesion against PRDX1 reduction in l05_catalase. Downstream the enzyme in
l11_nudt1 now has a real substrate supply rather than a pulse, and its
pyrophosphate reaches the cytosolic pool l05_dtd1 owns, where
l05b_nudt5_atp can spend it. What the enzyme does not catch is counted
as primers carrying 8-oxo-dGMP, in their own pool, kept apart from the
2-oxo and 8-oxo adenine primers so the four escape routes stay
separable.

Implemented and parse-checked only. Not exercised in a run.
"""

from cellmodel import Component, Quantity, Stock, U, T
from runs.contributions.l05_catalase import cytosolic as peroxide
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l05b_nudt1_oxo_atp import AdenylateOxidation
from runs.contributions.l05b_nudt1_oxo_datp import MutagenicExtension
from runs.contributions.l06_primosome import active as pol_alpha, primed
from runs.contributions.l10_pyruvate import dgtp
from runs.contributions.l11_nudt1 import deoxy as oxo_dgtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PurineNucleotideOxidation(AdenylateOxidation):
    source = (
        "The same effective one-step oxidation as in l05b_nudt1_oxo_atp, "
        "applied to the guanine nucleotide: one peroxide equivalent "
        "debited per lesion, with the hydroxyl radical chemistry and the "
        "transition metal lumped in. Established: guanine is the most "
        "readily oxidized base and 8-oxo-guanine the dominant lesion, so "
        "this runs faster than the adenine lesions. Assumed: fivefold, "
        "at 0.05/(U T). The ordering is defensible and the factor is not."
    )


# Declared and owned here: only the primers carrying the escaped lesion.
# The dGTP pool keeps its owner (l10_pyruvate) with its shared draw, the
# peroxide l05_catalase, the pyrophosphate l05_dtd1, the priming sites
# and complex l06_primosome, and the lesion itself and its hydrolysis
# l11_nudt1, where the policy for the two components that now draw on it
# sits with its declaration.
mutagenic = cell.stock(cytosol, "hybrid_primers_with_oxo_dgmp", U)
parts: tuple[Component, ...] = (
    PurineNucleotideOxidation(
        nucleotide=dgtp, oxidant=peroxide, damaged=oxo_dgtp, encounter=0.05 / (U * T),
    ).named("l05b_dgtp_eight_hydroxylation"),
    MutagenicExtension(
        primed=primed, available=pol_alpha, damaged=oxo_dgtp, handed=mutagenic,
        released=ppi,
    ).named("l05b_oxo_dgtp_misincorporation"),
)
# Compare the cytosolic peroxide pool loaded or empty at matched dGTP,
# NUDT1 and primed sites: the hydrolysis in l11_nudt1 then runs off a
# supplied lesion stream instead of a pulse, and what it misses shows up
# as primers rather than disappearing. Illustrative: both the lesion rate
# and the discrimination are assumed.
start: dict[Stock, Quantity] = {mutagenic: 0 * U}
