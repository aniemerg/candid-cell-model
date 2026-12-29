"""The outer arm's productive stroke needs local AMP or ADP, not ATP
alone, and the CFAP45:AK8 module is what makes that nucleotide local.

What the record supports, and what it does not. UniProt Q9UI46 pairs
DNAI1 with CFAP45 on the strength of Dougherty 2020 Nat Commun 11:5520
(PMID 33139725), which placed CFAP45 by proteomic profiling in an
axonemal module together with dynein ATPases, adenylate kinase AK8 and
CFAP52. That is shared membership in a co-purified module, not a
measured direct DNAI1-CFAP45 bond, and the two reported locations say
why a direct bond is not modelled here: DNAI1 is annotated to the
dynein axonemal particle, the cytoplasmic preassembly compartment,
while CFAP45 is in the axoneme. The two proteins can only meet after
the particle has delivered a finished arm.

The measured activity effect, which is absent from this cell. In the
same work, CFAP45-deficient cilia and flagella had normal morphology
and normal axonemal ultrastructure, so nothing was wrong with arm
assembly, yet sperm beat dyskinetically; microtubule sliding was
rescued by adding AMP or ADP together with ATP, and not by ATP alone.
That is a measured requirement of dynein-driven sliding for adenylate
species other than ATP. runs.contributions.l12_spokes models beat
demand as ATP hydrolysis scaled by spoke sets, with no such
requirement, and runs.contributions.l01_cfap45 already models the
other half of the record, CFAP45 anchoring AK8 and binding AMP, but
nothing joins the two. This module is that join: a productive stroke
of the assembled outer arm that is conditional on AMP or ADP being
available and on the CFAP45:AK8 module being there.

Why both conditions, and what the second one absorbs. This cell holds
one well-mixed cytosolic adenylate pool, so the shared AMP and ADP
pools cannot by themselves represent the local axonemal nucleotide the
experiment restored; in a well-mixed pool a CFAP45-null axoneme would
still see plenty. The CFAP45:AK8 term therefore stands for locality,
and what it absorbs is the whole difference between a local axonemal
adenylate pool and the shared cytosolic one. Resolving it means giving
the axoneme its own AMP, ADP and ATP pools, which is the next thing to
fix here, not a second mechanism layered on the first.

What changes over time: ATP is spent and ADP returned at a rate that
rises with the arm, with the sum of AMP and ADP, and with the anchored
CFAP45:AK8 module, saturating in each.

What another component sees, by stock:

* runs.contributions.l12_spokes owns the active axonemal arm. It is
  read and retained, never spent, so this adds a second demand beside
  its BeatDemand rather than replacing it; the arm is a catalyst here.
* runs.contributions.l10_exchange owns cytosolic ATP and ADP and the
  allocation policy on ATP, so this stroke queues behind every other
  ATP consumer in the cell and is throttled when ATP is scarce.
* runs.contributions.l01_cfap45 owns the anchored CFAP45:AK8 states and
  runs.contributions.l12_ak8 owns the adenylate reaction that runs on
  them. Both of those states are read here, never spent, so AK8 keeps
  its AMP, ADP and ATP interconversion. The coupling runs both ways:
  the stroke makes ADP, the module's AdenylateBuffer turns ATP and AMP
  into ADP, and l01_cfap45's own comparison follows free AMP and its
  effect on AMPK, so the stroke now moves that readout.
* runs.contributions.l05_dtd1 owns the AMP pool, read and not spent.

No new stock is declared. Nothing here is a new species, only a second
turnover of the arm already present, which is why there is no starting
amount to set; runs.contributions.l06_adgrv1 does the same.

Where DNAI1 enters, and the gap that leaves. In this cell DNAI1 pairs
with DNAI2 in runs.contributions.l12_dnai1 and is packaged into an
outer arm by runs.contributions.l12_shulin, but that packaged arm is
not yet joined to the axonemal precursor of l12_spokes, which has its
own supply. So the arm read here is the DNAI1-containing outer arm by
construction rather than by a traced chain, and joining l12_shulin's
finished arm to l12_spokes' precursor is the change that would make
DNAI1 supply actually limit this stroke. That join touches two other
owners' files and is named rather than done.

Conditional on the relevant state: the whole stroke needs a motile
axoneme, which l12_spokes leaves at zero by default, and an anchored
CFAP45:AK8 module, which l01_cfap45 leaves at zero by default.

Suggested comparison, once runs are enabled again: supply a motile
axoneme as l12_spokes describes, hold the arm and ATP fixed, and vary
accessible CFAP45 from 0 to 1 U; read the published stroke extent,
free AMP and ADP, and the basal beat demand beside it. Then repeat
with AMP withheld, which should suppress the stroke without touching
beat demand, the contrast the rescue experiment draws. Nothing here
predicts a beat frequency or a motility outcome.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_cfap45 import loaded as module_with_amp, pair as module_free
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l12_spokes import motor


class NucleotideSupportedStroke(Component):
    """Productive outer-arm turnover, gated on local AMP or ADP."""

    source = (
        "Measured, PMID 33139725 (Dougherty 2020 Nat Commun 11:5520; "
        "human CFAP45 patients, Cfap45-/- mouse sperm and isolated "
        "axonemes): microtubule sliding is restored by AMP or ADP "
        "together with ATP and not by ATP alone, while axonemal "
        "ultrastructure and arm content are normal. Direction and "
        "requirement only: the work reports no sliding rate, no "
        "nucleotide concentration series and no stoichiometry, so none "
        "is taken. Assumed: AMP and ADP are interchangeable for this "
        "requirement, which is what the rescue showed, so they enter as "
        "one sum rather than as separate terms. Assumed: 1 U half "
        "scales for that sum and for the module, the house half-scale, "
        "both replaceable and both the first numbers here to change. "
        "Borrowed: the 0.15/(U T) basal per-arm coefficient of "
        "l12_spokes.BeatDemand, so the fully supported stroke is the "
        "same size as the basal demand that module already assumes at "
        "1 U arm, and the two can be read against each other. One ATP "
        "to one ADP per stroke with phosphate implicit, as there. The "
        "arm and the CFAP45:AK8 module are both retained through every "
        "stroke: nothing is consumed but the nucleotide. Both CFAP45:AK8 "
        "states count, the empty one and the one holding AMP, because "
        "the record gives no reason to think the accessory AMP site "
        "changes whether the module is present. The hepatocyte copy "
        "numbers in the packet are from a tissue with no motile cilia "
        "and set no amount here."
    )
    arm: Stock = reads_amount(U)
    module_free: Stock = reads_amount(U)
    module_with_amp: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    tri: Stock = reads_amount(U)
    stroke = parameter(0.15 / (U * T), nonnegative=True)
    nucleotide_half = parameter(1 * U, within=(0.001, 1000))
    module_half = parameter(1 * U, within=(0.001, 1000))
    _available = mono + di
    _module = module_free + module_with_amp
    slide = cycle(
        rate=stroke * arm * tri
        * _available / (nucleotide_half + _available)
        * _module / (module_half + _module),
        per_cycle=[move(1, tri, di)],
        publish_extent=True,
    )


parts: tuple[Component, ...] = (
    NucleotideSupportedStroke(arm=motor, module_free=module_free,
                              module_with_amp=module_with_amp, mono=amp,
                              di=adp_c, tri=atp_c).named("l02b_outer_arm_sliding_stroke"),
)
# No stock is owned here, so there is no starting amount to declare.
start: dict[Stock, Quantity] = {}
