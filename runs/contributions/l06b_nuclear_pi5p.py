"""A nuclear PI5P pool with the phosphatase that makes it and the kinase
that takes it away.

R-HSA-6810410, "PI(4,5)P2 is dephosphorylated to PI5P by TMEM55B in the
nucleus", in Synthesis of PIPs in the nucleus, with PIP4P1 Q86T03 as the
catalyst group. The enzyme is already in this cell: l09_pip4p1 gives
TMEM55B a late endosomal cohort and branches the PIP4K product between it
and OCRL. The nucleus is not. This cell has no nuclear phosphoinositide at
all, so the reaction has nowhere to run, and that is what is added here,
together with the one kinase that makes the product's fate a real
alternative rather than an accumulation.

The question in two parts. Enzyme and form: a type I PI(4,5)P2
4-phosphatase, TMEM55B, acting in the nucleoplasm, where the lipid is not
in a bilayer facing the cytosol as at the endosome but in the
nucleoplasmic pools associated with speckles; the model does not resolve
that difference and the same equation is reused, which is stated rather
than hidden. Downstream, the changed form is distinguished because it has
two futures the substrate does not: the type II kinases can put a
4-phosphate back on PI5P and nothing can do that to PI(4,5)P2, and PI5P is
the form that nuclear PHD-finger readers bind. The first of those is
written here, as the nuclear PIP4K2B cohort that opposes the phosphatase;
the second is the measured consequence and is noted below as absent.

Evidence
- Zou, Marjanovic, Kisseleva, Wilson and Majerus, PNAS 104, 16834 (2007),
  the event's reference PMID 17940011: the type I PI(4,5)P2 4-phosphatase
  regulates stress-induced apoptosis, raising nuclear PI5P after stress.
  Measured in human cells. This is why the phosphatase cohort here starts
  empty and is written as a stress-conditional pulse: its documented role
  is an induced one, and supplying it is the comparison.
- l09_pip4p1 owns the endosomal cohort, the Q86T03 RHEA:25674 assignment,
  the PMID 16365287 4-phosphatase assignment and the 1/(U T) turnover
  borrowed from OCRL. Its component is reused unchanged for the nuclear
  cohort, so there is one definition of this chemistry.
- l10_pip4k2a owns the type II transfer equation, its measured ATP Km of
  5 µM (PMID 26774281) at the local 100 µM/U mapping and its assumed 1 U
  lipid midpoint. That component is reused unchanged for the nuclear beta
  cohort. The beta isoform is the predominantly nuclear one of the three,
  which is why it and not alpha is the opposing kinase here; l11_pip4k2b
  keeps its own endosomal cohort, as l10_pip4k2a keeps its own and notes
  "No plasma membrane pool mixing".

Measured, borrowed, assumed
- Measured: that TMEM55B is a PI(4,5)P2 4-phosphatase and that it raises
  nuclear PI5P under stress.
- Borrowed: both equations and all their constants, as above; the 20 T
  active lifetimes these two families carry in l09_pip4p1 and l11_pip4k2b;
  the shared cytosolic ATP, ADP and phosphate pools, which nuclear
  reactions in this cell already draw on, as l04_rnmt_t77 does.
- Assumed: a nuclear PIP4K2B cohort of 1 U with a balanced supply, so the
  kinase is constitutively present and the phosphatase is the variable, and
  that the nucleoplasmic lipid obeys the same midpoints as the endosomal
  one. No nuclear phosphoinositide concentration is converted to U here.
- Nuclear PI(4,5)P2 starts empty and has no modelled source. Its synthesis
  by a nuclear PIP5K1A at speckles is a real reaction and a separate
  Reactome event, not this one, so the pool is declared, started at zero
  and given its policy here, its owner, and the route is a conditional
  pulse in the way free DHA is in l11_alox12 and surface PI is in l11_scp2.
  Whoever implements the nuclear type I kinase should produce into this
  pool rather than declare a second one.
- Absent, and named so it is not mistaken for zero: the reader that makes
  this interesting. The cited work connects nuclear PI5P to ING2 and p53
  acetylation, and this cell has several p53 states but no ING2. The PI5P
  pool therefore carries an allocation policy from the start, so an ING2
  module can spend it without adding a second policy, and the apoptotic
  readout is not simulated by anything here.

Material and what another component sees
One inositol backbone is counted once across both nuclear pools. The
phosphatase releases one orthophosphate into the shared cytosolic pool and
the kinase spends one ATP for one ADP from the shared pools, so the
nuclear cycle is a real ATP cost and not free: with both enzymes present
the pair is a futile cycle that consumes ATP to hold a steady PI5P level,
which is the quantitative point worth running. Both enzymes are retained
and only their own cohorts are retired, each with one owner, here.

Comparison, once execution returns: supply nuclear PI(4,5)P2, then raise
the TMEM55B cohort from zero at a fixed nuclear PIP4K2B cohort and follow
both lipids, the phosphate released and the ATP spent. Then set the kinase
to zero, which should let PI5P accumulate instead of cycling, and compare
the ATP debit of the two cases. The difference is what the opposing kinase
costs.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_pip4p1 import EndosomalFourRemoval
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_pip4k2a import EndosomalAlphaTransfer
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class NuclearFourRemoval(EndosomalFourRemoval):
    source = (
        "PMID 17940011 places this activity in the nucleus and PMID "
        "16365287 the 4-phosphatase assignment. Reuse l09_pip4p1's "
        "equation and its OCRL-borrowed 1/(U T) turnover unchanged. The "
        "nucleoplasmic lipid is not a cytosol-facing bilayer leaflet and "
        "that difference is not resolved: the same midpointless linear "
        "law is applied, which is the approximation this reuse absorbs."
    )


class NuclearFourTransfer(EndosomalAlphaTransfer):
    source = (
        "Reuse l10_pip4k2a's type II equation and both of its constants "
        "for a nuclear PIP4K2B cohort, the predominantly nuclear isoform "
        "of the three. l11_pip4k2b keeps its endosomal cohort; this is a "
        "second compartmental cohort of one gene product, the pattern the "
        "PI4K2A and PI4K2B cohorts already follow here. No isoform-"
        "specific nuclear rate is available, so none is claimed."
    )


bis = cell.stock(nucleus, "nuclear_pi45p2", U)
five = cell.stock(nucleus, "nuclear_pi5p", U)
phosphatase = cell.stock(nucleus, "nuclear_active_pip4p1", U)
kinase = cell.stock(nucleus, "nuclear_free_pip4k2b", U)
parts: tuple[Component, ...] = (
    NuclearFourRemoval(enzyme=phosphatase, substrate=bis, product=five,
                       pi=phosphate_c).named("l06b_tmem55b_nuclear_removal"),
    # The transfer itself moved to l06b_nuclear_pip4k2_dimers when
    # R-HSA-6811522 was taken up: that event's catalyst is a PIP4K2 dimer,
    # and PMID 20583997 is specifically about the nuclear alpha-beta pair,
    # so the pool here is the free beta subunit and that module assembles
    # it, owns the dimers and carries the transfer. The NuclearFourTransfer
    # class stays here and is imported there, so the equation has one
    # definition. Nothing here imports that module.
    # Policies for the two lipid pools this module declares. PI5P carries
    # one from the start so a nuclear reader can spend it without adding a
    # second; see the note on ING2 above.
    Access(pool=bis).named("l06b_nuclear_pi45p2_access"),
    Access(pool=five).named("l06b_nuclear_pi5p_access"),
    # Free beta feeds both nuclear dimer assemblies and its own loss.
    Access(pool=kinase).named("l06b_nuclear_free_pip4k2b_access"),
    synthesis(phosphatase, 0 * U / T, source=(
        "PMID 17940011: the documented role is stress-induced, so supply "
        "a competent nuclear pulse rather than a constitutive cohort, as "
        "l09_pip4p1 does for the endosomal one."
    )),
    degradation(phosphatase, 0.05 / T, source="Borrow the 20 T lifetime of l09_pip4p1."),
    synthesis(kinase, 0.05 * U / T, source=(
        "Assume a constitutive nuclear beta subunit balanced at 1 U, so "
        "the phosphatase and the alpha subunit are the variables in the "
        "comparison."
    )),
    degradation(kinase, 0.05 / T, source="Borrow the 20 T lifetime of l11_pip4k2b."),
)
start: dict[Stock, Quantity] = {bis: 0 * U, five: 0 * U, phosphatase: 0 * U, kinase: 1 * U}
