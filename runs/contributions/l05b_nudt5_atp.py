"""R-HSA-2393939 led here. NUDT5's hydrolysis of ADP-ribose is already
in the cell (l07_nudt5), which set the other regime aside; this adds it.

That module hydrolyzes ADP-ribose to AMP and ribose 5-phosphate with the
Mg-dependent human dimer and says in its own words that it excludes "the
distinct pyrophosphate-dependent ATP-producing regime". So the event is
present and this deepens the step the same enzyme takes when
pyrophosphate is available, which is also the answer to what limits it.

Measured. Wright et al. 2016, Science 352(6290):1221,
doi:10.1126/science.aad9335, PMID 27257257, progestin-treated human
breast cancer cells: ADP-ribose released from poly(ADP-ribose) is
converted by NUDIX5 (NUDT5, Q9UKK9) to ATP in the presence of
pyrophosphate, and that ATP supply is required for hormone-induced
chromatin remodeling, transcription and proliferation. The same
pyrophosphate that makes this regime possible is what decides it:
without pyrophosphate the enzyme returns AMP and ribose 5-phosphate
through the reaction in l07_nudt5; with it, the same substrate and the
same enzyme yield ATP and ribose 5-phosphate instead. Balanced as
written: ADP-ribose plus pyrophosphate gives ATP plus ribose
5-phosphate, four phosphates on each side.

What changes over time, and what another component sees. The substrate
is the free linear ADP-ribose pool l05_adprm owns, which l05b_adprs_oaadpr
now supplies from the SIRT2 product and which the ADPRM and NUDT5
hydrolyses also draw on, so the three compete for it under the one
allocation policy l07_nudt5 put there. The pyrophosphate comes from the
cytosolic pool l05_dtd1 owns, where LHPP and the pyrophosphatases
already compete for it, so a change in pyrophosphate return is felt
here. The ATP goes to the shared pool l10_exchange owns, which is what
runs.accessibility spends when the PBAF remodeler opens a nucleosome,
and the pentose joins the ribose 5-phosphate pool. Material is accounted
on both sides and the catalyst is retained.

Not resolved, and stated rather than hidden. The paper's point is
compartmental: nuclear ATP rose while cytoplasmic and mitochondrial ATP
did not. This cell has one adenylate pool that the nuclear remodeler
already draws on, so the ATP made here is deliberately put into that
pool and the compartment separation is not represented. If a nuclear ATP
pool is introduced, this flow should be retargeted. A later report from
the same group attributes the ATP-synthesizing mode to a dephosphorylated,
destabilized form of the enzyme; this module reads the same dimer pool
l07_nudt5 owns for both regimes, so that stock absorbs the distinction
between them, and no second enzyme cohort is declared.

Implemented and parse-checked only. Not exercised in a run.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_adprm import adpr, r5p
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l07_nudt5 import active as nudt5_dimer
from runs.contributions.l10_exchange import atp_c


class PyrophosphateDependentAtpSynthesis(Component):
    source = (
        "PMID 27257257. Measured there: the pyrophosphate-dependent "
        "conversion of ADP-ribose to ATP by the human enzyme and its "
        "requirement for chromatin remodeling; no turnover number in "
        "these units is given. Borrowed from l07_nudt5, the owner of "
        "this enzyme pool: 1/T per active dimer and the 0.19 U "
        "ADP-ribose midpoint it maps from an apparent Km of 1.9 "
        "micromolar at pH 8.0 at an assumed 10 micromolar per U, with no "
        "correction for nuclear pH. Assumed: a 1 U pyrophosphate "
        "midpoint, the accessible-pyrophosphate scale l10_lhpp uses, and "
        "that the two regimes share one enzyme cohort rather than "
        "competing for it, since the enzyme is read and never occupied "
        "here or there; their extents therefore add, as that module "
        "already notes. Neither denominator can vanish: both midpoints "
        "are positive. Magnesium, water and protons buffered as there."
    )
    dimer: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    pentose: Stock = reads_amount(U)
    capacity = parameter(1 / T, nonnegative=True)
    half = parameter(0.19 * U, within=(0.001, 1000))
    phosphate_half = parameter(1 * U, within=(0.001, 1000))
    synthesize = cycle(
        rate=capacity * dimer * sugar / (half + sugar) * donor / (phosphate_half + donor),
        per_cycle=[spend(1, sugar), spend(1, donor), form(1, nucleotide), form(1, pentose)],
        publish_extent=True,
    )


# No new stock. The enzyme keeps its owner and its one supply and loss
# (l07_nudt5), the ADP-ribose and pentose pools l05_adprm, the
# pyrophosphate l05_dtd1 and the adenylate pool l10_exchange. Both pools
# this draws on already carry exactly one allocation policy, in
# l07_nudt5 and l10_lhpp, so none is added here.
parts: tuple[Component, ...] = (
    PyrophosphateDependentAtpSynthesis(
        dimer=nudt5_dimer, sugar=adpr, donor=ppi, nucleotide=atp_c, pentose=r5p,
    ).named("l05b_nudt5_adpr_to_atp"),
)
# To exercise the switch, supply the NUDT5 dimer and free ADP-ribose and
# compare pyrophosphate present or absent: the same enzyme and substrate
# then give either ATP, which the remodeler in runs.accessibility can
# spend, or the AMP of the hydrolysis in l07_nudt5. Illustrative only:
# nothing here predicts how much of either regime runs in a real nucleus.
start: dict[Stock, Quantity] = {}
