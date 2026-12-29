"""R-HSA-9731632. NUDT1 on N6-methyl-ATP, and what happens to the
monophosphate it leaves, which is the point of the reaction.

The four oxidized substrates of this enzyme now in the cell all end in a
monophosphate that goes nowhere: 8-oxo-dGMP in l11_nudt1, and the three
adenine lesions in the sibling modules, each a terminal tally, because
no fate for them was available. The methylated substrate claimed here is
different, and that is the reason to add it: its product has a named
enzyme waiting for it and a route back into the purine pool.

Measured. Scaletti, Pettke, Rudd and colleagues 2020, J Biol Chem,
PMID 32144205, PMC7152754, recombinant human MTH1: a low but measurable
activity with N6-methyl-ATP and none detectable with ATP itself; the
specific activity with N6-methyl-ATP is about elevenfold lower than with
N6-methyl-dATP, which is about twentyfold above unmethylated dATP. The
authors propose that MTH1 acts together with ADAL1 to keep
N6-methyl-(d)ATP out of DNA and RNA. The elevenfold ratio is the only
rate information carried into the code; the paper reports specific
activities rather than Km and kcat.

Rates, and what is assumed in them. Anchoring the methylated series to
the 8-oxo-dGTP reference of l11_nudt1 is an assumption: the deoxy
methylated form is taken to run at that reference, being a good
substrate there, and this ribonucleotide branch at a measured eleventh
of it, 0.09/T per unit enzyme. No Km was reported for it, so the house
1 U midpoint stands in. Unlike the adenine lesion branches, this one
carries no competitive denominator, because without a Km there is
nothing to divide the other substrates by; with every substrate loaded
this branch therefore runs faster than it should. Given its low measured
activity, that error is small, but it is an error and not an omission.

What another component sees, and where the material goes. The
monophosphate is deaminated by ADAL1, which releases methylamine and
leaves IMP. The IMP joins the cytosolic pool l12_impdh1 owns, where
IMPDH1 and IMPDH2 carry it on to the guanine nucleotides, so a
methylated adenylate that cannot be used is recovered as purine rather
than discarded. The methylamine joins the neutral methylamine pool
l08_rhag owns, under its existing shared draw, where MAOA (l10_maoa)
oxidizes it. The pyrophosphate returns to the cytosolic pool l05_dtd1
owns, which l05b_nudt5_atp spends with ADP-ribose. So one unusable
nucleotide is split three ways, each into a pool something else already
uses, and nothing is left as a tally.

Boundaries. The substrate arrives as a supplied pulse, as the oxidized
substrates do in l11_nudt1: methylated nucleotides enter the pool from
turnover of methylated nucleic acid and the salvage kinases, and neither
is modeled here, so this is an input and not a prediction of load. The
N6-methyl-dATP reaction of the same paper is a separate Reactome event
and is deliberately left for its own author; only the ratio between them
is used. ADAL1 kinetics were not found, so its rate and abundance are
assumed. Water buffered.

Implemented and parse-checked only. Not exercised in a run.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l08_rhag import free as methylamine
from runs.contributions.l11_nudt1 import enzyme
from runs.contributions.l12_impdh1 import imp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MethylAdenylateSanitation(Component):
    source = (
        "PMID 32144205 and R-HSA-9731632. Measured: MTH1 hydrolyzes "
        "N6-methyl-ATP, with no detectable activity on ATP, at about an "
        "eleventh of its specific activity on N6-methyl-dATP. Assumed: "
        "the methylated deoxynucleotide runs at the 1/T unit-enzyme "
        "reference l11_nudt1 uses for 8-oxo-dGTP, so this branch takes "
        "0.09 of it; and a 1 U half-saturation, the house midpoint, since "
        "no Km was reported. No competitive term for the other "
        "substrates, for want of that Km, which is a stated error rather "
        "than a claim of independence. The enzyme is read and retained, "
        "as in l11_nudt1, so no enzyme-substrate complex is counted. The "
        "denominator cannot vanish: half is 1 U. Water, protons and "
        "magnesium buffered. One monophosphate and one pyrophosphate per "
        "turnover, with the methyl group still on the base."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    monophosphate: Stock = reads_amount(U)
    diphosphate: Stock = reads_amount(U)
    capacity = parameter(1 / T, nonnegative=True)
    relative = parameter(0.09, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    hydrolyze = cycle(
        rate=relative * capacity * enzyme * substrate / (half + substrate),
        per_cycle=[spend(1, substrate), form(1, monophosphate), form(1, diphosphate)],
        publish_extent=True,
    )


class MethylAmpDeamination(Component):
    source = (
        "PMID 32144205 names ADAL1 as the partner that keeps methylated "
        "adenylate out of the nucleic acids alongside MTH1. ADAL1 "
        "(adenosine deaminase-like, UniProt Q6DHV7) hydrolyzes the N6 "
        "substituent from N6-methyl-AMP, which leaves IMP and releases "
        "methylamine: the carbon and nitrogen counts close with one "
        "methylamine per IMP. Assumed, every number here: no kinetic "
        "constants for this enzyme were found, so the rate is the house "
        "1/(U T) at unit enzyme and the abundance is a 1 U reference held "
        "by a balanced supply and loss, as l11_nudt1 does for NUDT1. "
        "Irreversible, with water and protons buffered. The enzyme is "
        "read and retained, not occupied."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    purine: Stock = reads_amount(U)
    amine: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    deaminate = cycle(
        rate=activity * enzyme * substrate,
        per_cycle=[spend(1, substrate), form(1, purine), form(1, amine)],
        publish_extent=True,
    )


# Declared and owned here: the methylated nucleotide, its monophosphate
# and ADAL1, whose one supply and one loss are both owned here since no
# ADAL1 message or translation is modeled. NUDT1 keeps its owner
# (l11_nudt1), the pyrophosphate l05_dtd1, the IMP pool l12_impdh1 and
# the methylamine l08_rhag with its shared draw. Each of the two pools
# declared here has a single component drawing on it, so neither needs a
# policy of its own.
substrate, monophosphate, adal1 = states = tuple(cell.stock(cytosol, name, U) for name in (
    "n6_methyl_atp", "n6_methyl_amp", "active_adal1",
))
parts: tuple[Component, ...] = (
    MethylAdenylateSanitation(
        enzyme=enzyme, substrate=substrate, monophosphate=monophosphate, diphosphate=ppi,
    ).named("l05b_nudt1_m6_atp_hydrolysis"),
    MethylAmpDeamination(
        enzyme=adal1, substrate=monophosphate, purine=imp, amine=methylamine,
    ).named("l05b_adal1_m6_amp_deamination"),
    synthesis(adal1, 0.1 * U / T, source="Balanced supply at the 1 U reference, as for NUDT1."),
    degradation(adal1, 0.1 / T, source="Assumed lifetime of ten turnover times, as for NUDT1."),
)
# Reference abundance, not a measurement. Supply N6-methyl-ATP with
# NUDT1 present and compare ADAL1 present or absent: with it, the
# methylated adenylate leaves as IMP and methylamine, and the IMPDH route
# and MAOA see it; without it, the monophosphate simply accumulates, as
# the oxidized monophosphates in the sibling modules do.
start: dict[Stock, Quantity] = {substrate: 0 * U, monophosphate: 0 * U, adal1: 1 * U}
