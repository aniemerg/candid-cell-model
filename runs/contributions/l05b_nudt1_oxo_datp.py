"""R-HSA-2395818. NUDT1 on 2-oxo-dATP, the substrate it clears best,
and the misincorporation that makes clearing it matter.

The deoxy counterpart of l05b_nudt1_oxo_atp. l11_nudt1 owns active
cytosolic NUDT1 and the 8-oxo-dGTP and 8-oxo-GTP branches; the previous
module added 2-oxo-ATP with its measured constants and a peroxide-driven
source for the lesion. This one adds the deoxyribonucleotide, which is
the species that reaches DNA, and follows it to the primer.

Measured. Fujikawa et al. 1999, J Biol Chem 274:18201-5, reported in
Table 2 of PMID 11139615 beside the ribonucleotide: 2-OH-dATP Km 8.3
micromolar, kcat 13.9 per second, kcat/Km 1.68 per second per
micromolar, the highest catalytic efficiency of any substrate listed
there, against 15.2 micromolar and 12.3 per second for 8-OH-dGTP.
Mapped as in l05b_nudt1_oxo_atp and l07_nudt5: 10 micromolar per U, so
0.83 U here, and the 1/T unit-enzyme turnover of the l11_nudt1 deoxy
branch stands for kcat 12.3, so this branch runs at 1.13 of it. All four
oxidized substrates now in the cell appear in this branch's competitive
denominator at their own measured Km.

What limits the step, and what another component sees. The lesion is
made here from the cytosolic dATP pool l02_rrm1 owns and one cytosolic
peroxide equivalent (l05_catalase), reusing the oxidation component of
l05b_nudt1_oxo_atp unchanged, so the damage route is silent without an
oxidative input and competes with PRDX1 reduction for the same peroxide.
Spending dATP is itself felt twice over: it is the allosteric inhibitor
that suppresses ribonucleotide reductase sites in l05_rnr_gdp, and it is
the nucleotide the primosome incorporates at handoff in l06_primosome.

Where the product goes, and what the sanitization prevents. Hydrolysis
returns pyrophosphate to the cytosolic pool l05_dtd1 owns, where the
pyrophosphatases and the ADP-ribose route in l05b_nudt5_atp use it, and
leaves 2-oxo-dAMP as a terminal tally that is not returned to the
deoxyadenylate inventory, as for 8-oxo-dGMP in l11_nudt1. The lesion
that escapes the enzyme is followed to its consequence: the primosome
can extend a primed site with 2-oxo-dATP instead of dATP, which is the
mutagenic event this enzyme exists to prevent. Those primers are counted
in a pool of their own rather than mixed into the correct handoffs, so
the two outcomes stay separable, and raising NUDT1 or lowering peroxide
lowers that count.

Assumed, and flagged. The polymerase branch is the weakest part: 2-OH-dATP
is a known polymerase substrate opposite template bases, which is why the
mutagenic route exists, but no incorporation efficiency for human
pol alpha-primase with this analog was found, so a tenfold discrimination
against it relative to dATP is assumed within an order of magnitude and
is replaceable. No template sequence, no proofreading and no repair are
modeled, as in l06_primosome; a damaged primer here only accumulates.
The one-sided competition noted in l05b_nudt1_oxo_atp applies again:
this branch sees the other three substrates, while the branches in
l11_nudt1 and the ribonucleotide branch do not see this one, since
making it mutual would need reciprocal imports.

Implemented and parse-checked only. Not exercised in a run.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_rrm1 import datp
from runs.contributions.l05_catalase import cytosolic as peroxide
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l05b_nudt1_oxo_atp import AdenylateOxidation, damaged as oxo_atp
from runs.contributions.l06_primosome import active as pol_alpha, primed
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_nudt1 import deoxy as oxo_dgtp, enzyme, ribo as oxo_gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class OxoDeoxyadenylateSanitation(Component):
    source = (
        "PMID 11139615 Table 2, with the deoxy values from Fujikawa et al. "
        "1999 J Biol Chem 274:18201-5, recombinant human MTH1. Measured: "
        "Km 8.3 micromolar and kcat 13.9 per second for 2-OH-dATP, against "
        "4.3 and 4.7 for 2-OH-rATP, 15.2 and 12.3 for 8-OH-dGTP and 55 and "
        "2.6 for 8-OH-rGTP. Mapped: 10 micromolar per U, giving 0.83, "
        "0.43, 1.52 and 5.5 U, and the l11_nudt1 deoxy turnover of 1/T as "
        "the kcat 12.3 reference, so this branch takes 1.13 of it. "
        "Assumed: competitive sharing of one site, so each other substrate "
        "enters the denominator divided by its own Km, and an enzyme that "
        "is read and retained rather than occupied, as in l11_nudt1, so no "
        "enzyme-substrate complex is counted. The denominator cannot "
        "vanish: this Km is positive. Water, protons and magnesium "
        "buffered. One monophosphate and one pyrophosphate per turnover."
    )
    enzyme: Stock = reads_amount(U)
    damaged: Stock = reads_amount(U)
    other_deoxy: Stock = reads_amount(U)
    other_ribo: Stock = reads_amount(U)
    other_adenine: Stock = reads_amount(U)
    monophosphate: Stock = reads_amount(U)
    diphosphate: Stock = reads_amount(U)
    capacity = parameter(1 / T, nonnegative=True)
    relative = parameter(1.13, nonnegative=True)
    half = parameter(0.83 * U, within=(0.001, 1000))
    deoxy_half = parameter(1.52 * U, within=(0.001, 1000))
    ribo_half = parameter(5.5 * U, within=(0.001, 1000))
    adenine_half = parameter(0.43 * U, within=(0.001, 1000))
    hydrolyze = cycle(
        rate=relative * capacity * enzyme * damaged / (
            half * (
                1 + other_deoxy / deoxy_half + other_ribo / ribo_half
                + other_adenine / adenine_half
            ) + damaged
        ),
        per_cycle=[spend(1, damaged), form(1, monophosphate), form(1, diphosphate)],
        publish_extent=True,
    )


class MutagenicExtension(Component):
    source = (
        "The reason the enzyme matters: 2-OH-dATP that escapes it is a "
        "polymerase substrate and its incorporation is mutagenic, which "
        "is the premise of R-HSA-2395818 and of the MTH1 literature. "
        "Borrowed: the extension step of l06_primosome, including the "
        "value of its 1/(U T) rate, copied here rather than shared so "
        "neither module reaches into the other's parameters, its traced "
        "single-residue accounting and its "
        "return of the complex to the free pool, so a damaged handoff "
        "costs the same site and releases the same one pyrophosphate as "
        "a correct one. Assumed: tenfold discrimination against the "
        "analog relative to dATP; no incorporation efficiency for human "
        "pol alpha-primase with 2-OH-dATP was found, so this factor is "
        "arbitrary within an order of magnitude and is the number to "
        "replace first. No template sequence, proofreading or repair, as "
        "in l06_primosome, so these primers only accumulate and nothing "
        "downstream reads them yet. The site is taken from the same "
        "primed pool the correct handoff draws on, under that module's "
        "allocation policy."
    )
    primed: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    damaged: Stock = reads_amount(U)
    handed: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    extension = parameter(1 / (U * T), nonnegative=True)
    discrimination = parameter(0.1, nonnegative=True)
    extend = cycle(
        rate=discrimination * extension * primed * damaged,
        per_cycle=[move(1, primed, handed), form(1, available), move(1, damaged, released)],
        publish_extent=True,
    )


# Declared and owned here: the deoxy lesion, its monophosphate and the
# primers that carry it. The enzyme and the other oxidized substrates
# keep their owners (l11_nudt1, l05b_nudt1_oxo_atp), dATP l02_rrm1, the
# peroxide l05_catalase, the pyrophosphate l05_dtd1, and the priming
# sites and complex l06_primosome. Two components here draw on the deoxy
# lesion, so it carries one policy, owned with it.
damaged, monophosphate, mutagenic = states = tuple(cell.stock(cytosol, name, U) for name in (
    "oxo_datp", "oxo_damp", "hybrid_primers_with_oxo_damp",
))
parts: tuple[Component, ...] = (
    AdenylateOxidation(nucleotide=datp, oxidant=peroxide, damaged=damaged,
                       ).named("l05b_datp_two_hydroxylation"),
    OxoDeoxyadenylateSanitation(
        enzyme=enzyme, damaged=damaged, other_deoxy=oxo_dgtp, other_ribo=oxo_gtp,
        other_adenine=oxo_atp, monophosphate=monophosphate, diphosphate=ppi,
    ).named("l05b_nudt1_oxo_datp_hydrolysis"),
    MutagenicExtension(
        primed=primed, available=pol_alpha, damaged=damaged, handed=mutagenic,
        released=ppi,
    ).named("l05b_oxo_datp_misincorporation"),
    Access(pool=damaged).named("l05b_oxo_datp_access"),
)
# Compare matched dATP, NUDT1 and primed sites with the cytosolic
# peroxide pool loaded or empty, and then at lowered NUDT1: the same
# oxidative input then leaves more lesions, more damaged primers and less
# pyrophosphate returned. Illustrative: the lesion rate and the
# polymerase discrimination are both assumed, so no mutation frequency
# is predicted.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
