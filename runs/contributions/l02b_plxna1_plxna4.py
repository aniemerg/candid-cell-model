"""SEMA3A needs plexin-A1 and plexin-A4 together, so the signalling unit
is a mixed pair and each homodimer route loses a liganded site to it.

The step behind the signed edge, and why this is not the existing one.
runs.contributions.l05_plxna4 already carries the first two records of
this assignment: Suto 2005 J Neurosci (PMID 15814794) and Yaron 2005
Neuron (PMID 15721238), both mouse neurons, giving PLXNA4 as the plexin
that carries SEMA3A with NRP1. That module commits one PLXNA4 with one
NRP1 and one SEMA3A, pairs two such units into a PLXNA4 homodimer and
has the dimer reset membrane RAP1B-GTP, and it names its own gap in so
many words: "Mixed dimers across contexts or with other plexins ... are
not modeled."

The third record is the one that closes that gap. Measured, Sabag 2014
J Cell Sci 127:5240 (PMID 25335892, human endothelial and glioblastoma
cells): SEMA3A signalling depended on NRP1, plexin-A1 and plexin-A4
together, silencing either plexin abolished it, silencing plexin-A2 did
not affect it, and PLXNA4 overexpression restored SEMA3A signalling in
plexin-A1-silenced cells. SEMA3B instead required PLXNA4 with
plexin-A2, and PLXNA4 overexpression did not restore it when plexin-A2
was silenced. So for SEMA3A the physiological receptor is a mixed
plexin-A1:plexin-A4 unit on NRP1, not a homodimer of either, and that
is what this module adds.

What changes over time: one liganded NRP1:PLXNA1 site and one liganded
NRP1:PLXNA4 site pair reversibly into a mixed signalling dimer, which
hydrolyses membrane RAP1B-GTP and releases one phosphate per event.

What another component sees, by stock:

* runs.contributions.l01_sema3a owns liganded_nrp1_plxna1 and
  runs.contributions.l01_plexin_rap pairs two of them into the PLXNA1
  homodimer. Every site taken into a mixed pair is one that homodimer
  cannot have, and single unpaired sites are also what l01_sema3a reads
  for its CDK5-CRMP2 priming term, so mixed pairing lowers CRMP2
  priming as well. That file now carries the finite share policy its
  site pool needs, since this is its second consumer.
* runs.contributions.l05_plxna4 owns liganded_nrp1_plxna4 and pairs two
  into its own homodimer. Same trade there, and that file now carries
  the policy for that pool too. Its SEMA6A arm is untouched, which is
  right: the mixed requirement is reported for the class 3 ligand.
* runs.contributions.l05_rap1b owns membrane RAP1B-GTP and GDP and
  their policies. The mixed dimer is a third plexin GAP drawing on the
  same switch, beside the PLXNA1, PLXNA2 and PLXNA4 homodimers, so
  RAP1B-GTP reset here is RAP1B-GTP that does not reach talin1
  recruitment in that module. Phosphate goes to the shared cytosolic
  pool of runs.contributions.l10_nak.
* SEMA3A and NRP1 themselves are not drawn on again here. They were
  already spent when each single site formed, in l01_sema3a and
  l05_plxna4 respectively, so pairing consumes no further ligand and
  the two receptor chains stay conserved across single, mixed and
  homodimeric states.

What is left out. SEMA3B's measured requirement for plexin-A2 with
PLXNA4 is the other half of the same record and is not built here: the
SEMA3B route in runs.contributions.l06_sema3b runs on NRP2 with
PLXNA1, so wiring PLXNA4 and plexin-A2 into it would mean reworking
that module's receptor rather than adding to it, and that belongs to
its owner. The record's finding that overexpressed plexin-A2 can
substitute for either partner and abolish ligand discrimination is also
left out: it is an overexpression result, not a physiological step.

Conditional on the relevant state: both single sites must exist, which
needs SEMA3A, NRP1 and both surface plexins supplied. All are zero in
the default cell, so the mixed route is off unless a run asks for the
endothelial or neuronal cohort. Context note: PMID 25335892 is in
endothelial and glioblastoma cells while the two 2005 records are mouse
neurons; the mixed requirement is taken as the molecular form of the
receptor and not as a claim about either cell type.

Suggested comparison, once runs are enabled again: with SEMA3A and NRP1
supplied, hold surface PLXNA1 fixed and vary surface PLXNA4 from 0 to
1 U; read mixed dimers against both homodimers, RAP1B-GTP, RAP1B-talin1
and CRMP2 priming. With PLXNA4 absent the mixed unit should vanish
while the PLXNA1 homodimer persists, which is the contrast the
silencing experiment draws without reproducing it. Nothing here
predicts axon guidance or an angiogenic outcome.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_sema3a import site as plxna1_site
from runs.contributions.l05_plxna4 import class3_site as plxna4_site
from runs.contributions.l05_rap1b import active as rap1b_gtp, idle as rap1b_gdp
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MixedPlexinGap(Component):
    """One PLXNA1 and one PLXNA4 liganded site per signalling unit."""

    source = (
        "This is l01_plexin_rap.PlexinRapGap's law with two distinct "
        "site pools instead of one, which is why it is written out "
        "rather than subclassed: that class pairs a pool with itself. "
        "Every coefficient is borrowed from it unchanged, 0.5/(U T) "
        "pairing, 0.5/T release giving a 2 T dimer residence, and 1/(U T) "
        "hydrolysis at unit dimer, itself from PMID 22253263 on purified "
        "plexin intracellular regions where dimerization activates the "
        "Rap GAP. So the mixed unit differs from the two homodimers by "
        "composition alone and not by an assumed rate. Measured, PMID "
        "25335892 (human endothelial and glioblastoma cells): SEMA3A "
        "signalling needs NRP1 with both plexin-A1 and plexin-A4, and "
        "either silencing abolishes it. Direction and requirement only; "
        "no affinity, stoichiometry or rate is reported there, so none "
        "is taken. Assumed: one of each plexin per unit, the simplest "
        "form that makes both silencing results follow, and the same "
        "two-site geometry the homodimers already use. What that "
        "absorbs: any higher-order plexin cluster, any cis arrangement "
        "on one NRP1, and whether the two chains contribute one shared "
        "GAP site or two. Borrowed across the family and not shown for "
        "the mixed unit specifically: that it has GAP activity at all. "
        "One GDP is retained on the switch and one phosphate released "
        "per RAP1B, water buffered, and both sites are returned whole "
        "when the pair comes apart."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    pairing = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    join = cycle(
        rate=pairing * first * second,
        per_cycle=[spend(1, first), spend(1, second), form(1, dimer)],
        publish_extent=True,
    )
    leave = cycle(
        rate=off * dimer,
        per_cycle=[spend(1, dimer), form(1, first), form(1, second)],
    )
    reset = cycle(
        rate=activity * dimer * loaded,
        per_cycle=[move(1, loaded, spent), form(1, pi)],
        publish_extent=True,
    )


# Owned here: the mixed dimer only. Both liganded sites keep their
# owners, l01_sema3a and l05_plxna4, and both now carry the allocation
# policy a second consumer needs, declared in their own files. RAP1B and
# phosphate keep l05_rap1b and l10_nak. No synthesis or degradation is
# declared: the two plexins have their own supply and loss in
# l05_plxna4 and on the PLXNA1 side, and liganded units are treated as
# protected there, so adding loss to the pair would double-count.
dimer = cell.stock(cytosol, "liganded_nrp1_plxna1_plxna4", U)
parts: tuple[Component, ...] = (
    MixedPlexinGap(first=plxna1_site, second=plxna4_site, dimer=dimer, loaded=rap1b_gtp,
                   spent=rap1b_gdp, pi=phosphate_c).named("l02b_plxna1_plxna4_mixed_gap"),
)
# The pair itself is spent by one cycle only, its own release, and is
# read as a catalyst by the reset, so it needs no allocation policy.
# Zero is a stated starting condition, not an unknown: the pair forms
# only once both single liganded sites exist.
start: dict[Stock, Quantity] = {dimer: 0 * U}
