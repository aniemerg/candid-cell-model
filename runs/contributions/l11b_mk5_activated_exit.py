"""The activated arm: only Ser-marked MAPK6 and MAPK4 bind MK5, mark its
Thr182 in the nucleus, and carry the active kinase out to the cytosol,
where anchoring holds it before it reaches HSPB1.

R-HSA-5687120 (Reactome human release 99, in R-HSA-5687128 MAPK6/MAPK4
signaling) moves the p-S MAPK6,4 : p-T182 MAPKAPK5 complex to the
cytosol. This is the phosphorylated counterpart of R-HSA-5687109, whose
unprimed complex l11b_mk5_relocation carries out; the step that is
distinct here, and that its two added references establish, is that the
activation loop mark on the atypical MAPK is what licenses the
interaction at all, and that the exported complex is the active MK5
species rather than free MK5.

PMID 18248330 (Perander et al., Biochem J 2008;411:613-22; ERK4 in
HEK293 and COS cells): Ser186 of the S-E-G motif that replaces the
classical T-X-Y activation loop is phosphorylated in vivo by an upstream
ERK4 kinase, not by autophosphorylation, since kinase-dead ERK4 still
carries the mark. ERK4 in which Ser186 is replaced by alanine or by the
phospho-mimetic glutamate cannot activate MK5, and Ser186 is also
required for cytoplasmic anchoring of MK5; both defects reflect impaired
interaction with MK5. Co-expressing MK5 raises Ser186 phosphorylation
independently of MK5 activity but dependent on interaction, so binding
either blocks dephosphorylation of the site or helps the upstream kinase.
PMID 15577943 (Seternes et al., EMBO J 2004;23:4780-91, with the 2005
erratum; HeLa, ERK3-null mouse fibroblasts and PC12 cells) is the
companion result for ERK3: a specific ERK3-MK5 interaction whose binding
gives nuclear exclusion of both proteins and ERK3-dependent
phosphorylation and activation of MK5 in vitro and in vivo, with
endogenous MK5 activity cut by ERK3 knockdown or ERK3 deletion, and with
MK5 depletion causing a dramatic reduction in endogenous ERK3 -- MK5 acts
as a chaperone for ERK3. PMID 16971392 extends both to ERK4, and PMID
22800433 is the IGF2BP1 repression of the MAPK4 message already
implemented in l06_mapk4, which sets how much ERK4 exists to be marked.

Which source and destination see opposing changes. The primed cytosolic
pools `mapk6_pser189` and `erk4_p186` and the nuclear MK5 pool fall as
the nuclear complexes form; the complexes then leave the nucleus, so the
nuclear side empties while the cytosolic anchored complexes and finally
the shared `active_mapkapk5` pool rise. One `available_xpo1` and one
nuclear `ran_gtp` go out and come back per complex through the RanBP2
stripping, hydrolysis and recycle steps l08_cby1 owns, against every
other export route drawing on those two pools. ATP is debited once per
MK5 molecule activated.

What uses the delivered cargo and the recycled carrier. The active MK5
delivered to the cytosol is read by l12_mk5, which marks HSPB1 Ser82 and
releases ACTB from the HSPB1 buffer, so a change in exportin supply or in
PAK3 priming reaches actin availability through this route. The kinase
itself is the recycled catalyst: it returns to its primed pool able to
bind another MK5, which is why complex formation here spends MK5 and not
the MAPK. Where this sits next to existing work: l01_mapk6 and l06_mapk4
already activate MK5 directly in the cytosol from free primed kinase.
That remains the lumped route for molecules that never enter the nucleus;
this one resolves the compartment the two references place the reaction
in. Any single MK5 molecule takes one path or the other, not both, and
the two draw on the same `latent_mk5` pool under its existing policy.
Folding the lumped route into this one is left for whoever next owns
those modules.

Quantities. Measured: none; all four references are qualitative on rates.
Borrowed: the 1/(U T) encounter and 2 T residence of the unprimed capture
in l11b_mk5_relocation, the single effective activating phosphate and
1/(U T) transfer scale of the Erk3Relay and Erk4Relay steps, the
l05_mitf_exit passage and RanBP2 stripping rates through MitfExit, and
the 0.05/T protected lifetime assumed for the unprimed ERK3 complex.
Assumed: that the cytoplasmic anchoring PMID 18248330 reports doubles the
l08_cby1 2 T cytosolic complex residence, giving 0.25/T release; no
anchoring lifetime is reported. Limiting cases: the S186E result shows a
phospho-mimetic does not substitute for the real mark, so the mark is
treated as strictly required and no basal binding of unprimed kinase to
MK5 is allowed on this arm -- the unprimed arm in l11b_mk5_relocation
carries that traffic instead and delivers latent MK5. The protection of
the Ser186 mark by bound MK5 is not modeled, because no phosphatase acts
on these sites in this cell, so there is nothing yet to protect from.
Retiring a complex retires its MK5 and its phosphates with it.
Implemented without execution on an illustrative U,T scale.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions import l01_mapk6 as erk3, l06_mapk4 as erk4, l08_cby1 as pore
from runs.contributions.l09_turnover import Access
from runs.contributions.l11b_mk5_relocation import ComplexExit, Mk5Capture, nuclear_mk5
from runs.contributions.l12_mk5 import mk5 as active_mk5
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class PrimedMk5Capture(Mk5Capture):
    source = (
        "PMID 18248330: ERK4 Ser186 is required for interaction with "
        "MK5, with both alanine and phospho-mimetic glutamate "
        "substitutions unable to activate it; PMID 15577943 for the "
        "ERK3 interaction and nuclear exclusion of both partners. Only "
        "the Ser-marked kinase binds on this arm. Reuse the unprimed "
        "capture rates unchanged: 1/(U T) encounter and 2 T residence, "
        "one kinase and one latent MK5 per complex. No affinity "
        "difference between the primed and unprimed pairs is claimed; "
        "what differs is that this complex can mark Thr182."
    )


class Thr182Marking(Component):
    source = (
        "PMID 15577943 for ERK3-dependent phosphorylation and "
        "activation of MK5 in vitro and in vivo, PMID 18248330 for the "
        "same with ERK4 and its Ser186 requirement. Resolve one "
        "effective activating phosphate on Thr182 per complex, as the "
        "cytosolic Erk3Relay and Erk4Relay steps already do, at one "
        "ATP each and the 1/(U T) transfer scale those steps use. The "
        "kinase is inside the complex, so the reaction is written on "
        "the complex and unit ATP rather than as a bimolecular "
        "encounter. Mg and protons buffered. Reversal is not modeled: "
        "no phosphatase for Thr182 is present in this cell, so the "
        "mark persists until the complex or the released MK5 is "
        "retired, which the existing 10 T active MK5 loss covers."
    )
    complexed: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    mark = cycle(rate=transfer * complexed * atp,
                 per_cycle=[move(1, complexed, marked), move(1, atp, adp)], publish_extent=True)


class AnchoredRelease(Component):
    source = (
        "PMID 18248330: Ser186 is required for cytoplasmic anchoring of "
        "MK5, so the arrived complex is the anchored species rather "
        "than a transient one. Assume anchoring doubles the l08_cby1 2 T "
        "cytosolic complex residence, giving 0.25/T; no anchoring "
        "lifetime is reported. Release hands the kinase back to its "
        "primed pool, retaining the catalyst, and delivers active MK5 "
        "to the shared pool l12_mk5 reads. Re-binding of released "
        "active MK5 by cytosolic kinase is not modeled, so the "
        "anchored fraction at steady state is understated."
    )
    arrived: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    release = parameter(0.25 / T, nonnegative=True)
    split = cycle(rate=release * arrived,
                  per_cycle=[move(1, arrived, kinase), form(1, active)], publish_extent=True)


# Each state holds one Ser-marked atypical MAPK and one MK5; the marked states
# add one Thr182 phosphate, and the in-transit states one XPO1 and one Ran-GTP.
erk3_pair, erk3_marked, erk3_loaded = (cell.stock(nucleus, name, U) for name in (
    "nuclear_mapk6_pser189_mapkapk5", "nuclear_mapk6_pser189_mapkapk5_pt182",
    "xpo1_ran_mapk6_pser189_mapkapk5_pt182",
))
erk4_pair, erk4_marked, erk4_loaded = (cell.stock(nucleus, name, U) for name in (
    "nuclear_erk4_p186_mapkapk5", "nuclear_erk4_p186_mapkapk5_pt182",
    "xpo1_ran_erk4_p186_mapkapk5_pt182",
))
erk3_arrived, erk4_arrived = (cell.stock(cytosol, name, U) for name in (
    "xpo1_ran_mapk6_pser189_mapkapk5_pt182", "xpo1_ran_erk4_p186_mapkapk5_pt182",
))
erk3_anchored, erk4_anchored = (cell.stock(cytosol, name, U) for name in (
    "mapk6_pser189_mapkapk5_pt182", "erk4_p186_mapkapk5_pt182",
))
states = (erk3_pair, erk3_marked, erk3_loaded, erk4_pair, erk4_marked, erk4_loaded,
          erk3_arrived, erk4_arrived, erk3_anchored, erk4_anchored)
parts: tuple[Component, ...] = (
    # Marking competes with dissociation on each primed complex; export capture
    # competes with retirement on each marked complex. Nuclear MK5 keeps the
    # policy declared with it in l11b_mk5_relocation, the primed MAPK6 pool the
    # share inside MitoticErk3, and the primed ERK4 pool the policy added to
    # its owner l06_mapk4 with this change.
    *(Access(pool=pool).named(label) for pool, label in (
        (erk3_pair, "l11b_primed_mapk6_mk5_access"),
        (erk3_marked, "l11b_marked_mapk6_mk5_access"),
        (erk4_pair, "l11b_primed_erk4_mk5_access"),
        (erk4_marked, "l11b_marked_erk4_mk5_access"),
    )),
    PrimedMk5Capture(kinase=erk3.active, substrate=nuclear_mk5,
                     complexed=erk3_pair).named("l11b_primed_mapk6_mk5_capture"),
    PrimedMk5Capture(kinase=erk4.active, substrate=nuclear_mk5,
                     complexed=erk4_pair).named("l11b_primed_erk4_mk5_capture"),
    Thr182Marking(complexed=erk3_pair, marked=erk3_marked, atp=erk3.atp_c,
                  adp=erk3.adp_c).named("l11b_mapk6_mk5_thr182"),
    Thr182Marking(complexed=erk4_pair, marked=erk4_marked, atp=erk3.atp_c,
                  adp=erk3.adp_c).named("l11b_erk4_mk5_thr182"),
    ComplexExit(cargo=erk3_marked, receptor=pore.xpo1, ran=pore.ran_gtp, bound=erk3_loaded,
                arrived=erk3_arrived, ranbp2=pore.ranbp2, stripped=pore.stripped,
                outside=erk3_anchored).named("l11b_marked_mapk6_mk5_export"),
    ComplexExit(cargo=erk4_marked, receptor=pore.xpo1, ran=pore.ran_gtp, bound=erk4_loaded,
                arrived=erk4_arrived, ranbp2=pore.ranbp2, stripped=pore.stripped,
                outside=erk4_anchored).named("l11b_marked_erk4_mk5_export"),
    AnchoredRelease(arrived=erk3_anchored, kinase=erk3.active,
                    active=active_mk5).named("l11b_mapk6_mk5_anchored_release"),
    AnchoredRelease(arrived=erk4_anchored, kinase=erk4.active,
                    active=active_mk5).named("l11b_erk4_mk5_anchored_release"),
    degradation(erk3_marked, 0.05 / T, source=(
        "PMID 15577943 reports MK5 depletion dramatically reduces endogenous "
        "ERK3, so bound ERK3 is protected; reuse the 0.05/T assumed for the "
        "unprimed complex in l11b_mk5_relocation rather than assume a second "
        "value. Retiring the complex retires its MK5 and phosphates too.")),
    degradation(erk4_marked, 0.05 / T, source=(
        "Keep the 20 T l06_mapk4 ERK4 residence in complex, which PMID "
        "16971392 supports by finding ERK4 stability unchanged by MK5.")),
)
# Empty by default: nothing forms until PAK3 has primed a kinase and MK5 has
# entered the nucleus, both conditional inputs owned elsewhere.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
