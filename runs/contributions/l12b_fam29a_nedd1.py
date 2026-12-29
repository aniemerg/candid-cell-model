"""FAM29A takes NEDD1 tetramers to existing spindle microtubules, so
amplification competes with the centrosomal route for the same cohort.

Implemented and parse-checked only. Not exercised in a run: no step,
import or simulation of this module has been performed, so nothing here
is demonstrated behaviour.

Evidence
--------
Q8NHV4 (UniProtKB 2026_04, NEDD1): required for mitosis progression,
microtubule organizing centre and centrosome, GO:0043015 enables
gamma-tubulin binding (IBA), GO:0005813 located_in centrosome (IDA,
PMID 21399614). Two of the three referenced records are already coded:
PMID 19509060 is the Cdk1-then-Plk1 route of l12_nedd1_plk, and the
centrosomal gamma-TuRC recruitment is in l12_nedd1. The third,
PMID 19029337, is a separate site and is what this module adds.

PMID 19029337 (Zhu, Coppinger, Jang, Yates, Fang 2008, J Cell Biol
183:835-848; mammalian cells, RNAi with nocodazole release): the
spindle-associated protein FAM29A (augmin subunit, now HAUS6) interacts
with the NEDD1-gamma-tubulin complex and recruits it to the spindle,
which in turn promotes microtubule polymerization. Measured: depletion
of FAM29A reduces spindle microtubule density and the number of
microtubules in a kinetochore fibre; FAM29A is *not* involved in
nucleation from centrosomes or from chromatin, but is required for the
subsequent increase in microtubule mass after release from nocodazole.
FAM29A preferentially associates with kinetochore microtubules. The
paper's own framing is microtubule-dependent microtubule amplification:
new microtubules are generated from preexisting ones.

What is coded
-------------
The limiting item here is the NEDD1 tetramer, and a second, distinct
site competes for it. l12_nedd1 spends tetramers on centrosomal rings
and l12_nedd1_plk spends them on Cdk1 priming toward the Plk1 route; a
tetramer held by FAM29A on the spindle is available to neither. The
held complex then loads gamma-tubulin equivalents and nucleates through
the same NeddRecruitment class and the same soluble and polymer tubulin
pools of l06_ift74, so the change another component sees is twofold:
fewer tetramers for the two centrosomal routes, and fewer soluble
alpha/beta dimers, now in the lattice, for the IFT74 route.

Conditional on cell state, as the record requires: capture is gated on
the amount of existing polymer, since FAM29A acts on preexisting spindle
microtubules and not at the centrosome or on chromatin. Growth from the
loaded rings returns dimers to that same polymer pool, which is the
amplification the paper describes, so the gate opens as the lattice
grows. With no FAM29A and no polymer the route is silent and the
centrosomal routes are untouched.

Approximations, stated
----------------------
Measured in direction only: more FAM29A gives more spindle microtubule
mass. The paper reports densities and fibre counts in depleted versus
control cells, not rates or affinities, so no rate here is measured.

Borrowed: the 1/(U T) encounter scale used throughout this cell, and the
2 T dwell of RingActivation in l01_nme7, reused for the FAM29A hold.
The whole ring-loading and growth step is inherited unchanged from
l12_nedd1, including 14 gamma-tubulin equivalents per ring
(PMID 38609661 there) and unit relative growth per loaded ring; no
amplification gain above the centrosomal route is invented, although
the record would support a higher one near kinetochore fibres.

Assumed: the 1 U midpoint of the polymer gate. It is a placeholder for
the density of preexisting microtubules at which half the FAM29A
encounters find a lattice, with no mapping from amounts to a spindle
density. Assumed: one NEDD1 tetramer per FAM29A unit, with the augmin
octamer and its other seven subunits absorbed into that one unit, since
the record identifies FAM29A as the interacting subunit and this cell
has no augmin complex.

Assumed: the basal tetramer is the cohort taken. PMID 19029337 reports
the interaction with the NEDD1-gamma-tubulin complex without resolving
whether the Cdk1 and Plk1 marks of l12_nedd1_plk are needed for the
spindle pool, so the five-mark pool is left to the centrosomal route
there. Drawing the spindle pool from the marked tetramers instead is the
replacement if that requirement is established.

Unknown, not zero: no spindle FAM29A by default. It is a supplied input,
as the NEDD1 monomers and gamma-tubulin cohorts around it are; this cell
has no FAM29A translation and none is declared here.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs.contributions.l12_nedd1 import NeddRecruitment, gamma, polymer, soluble, tetramer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AugminHold(Component):
    source = (
        "PMID 19029337: FAM29A interacts with the NEDD1-gamma-tubulin "
        "complex and recruits it to the spindle; it does not act at "
        "centrosomes or on chromatin, and is required for the increase "
        "in microtubule mass after nocodazole release. So capture is "
        "gated on existing polymer, with an assumed 1 U half point and "
        "one tetramer per FAM29A unit. Borrowed 1/(U T) encounter and "
        "2 T dwell. The hold absorbs the other augmin subunits and the "
        "preference for kinetochore microtubules, neither of which this "
        "cell distinguishes."
    )
    scaffold: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    capture = cycle(
        rate=association * scaffold * chain * lattice / (half + lattice),
        per_cycle=[spend(1, scaffold), spend(1, chain), form(1, held)],
        publish_extent=True,
    )
    release = cycle(
        rate=off * held,
        per_cycle=[spend(1, held), form(1, scaffold), form(1, chain)],
    )


class SpindleRecruitment(NeddRecruitment):
    source = (
        "PMID 19029337: the spindle-recruited NEDD1-gamma-tubulin "
        "complex promotes microtubule polymerization. Ring loading, the "
        "14 gamma per ring and the growth per loaded ring are inherited "
        "unchanged from l12_nedd1, with unit relative gain; no higher "
        "amplification gain is assumed for the spindle site."
    )


scaffold = cell.stock(cytosol, "spindle_fam29a", U)
held = cell.stock(cytosol, "spindle_fam29a_nedd1", U)
occupied = cell.stock(cytosol, "spindle_nedd1_gamma_turc", U)
# tetramer keeps its one policy in l12_nedd1, gamma in l05_brsk1 and the
# soluble dimers in l06_ift74. The held complex is drawn both by its own
# release and by ring loading, so its single policy is the inherited
# share of SpindleRecruitment, here with its declaration.
parts: tuple[Component, ...] = (
    AugminHold(scaffold=scaffold, chain=tetramer, lattice=polymer,
               held=held).named("l12b_fam29a_nedd1_hold"),
    SpindleRecruitment(enzyme=held, gamma=gamma, occupied=occupied,
                       dimers=soluble, lattice=polymer,
                       gain=1).named("l12b_fam29a_spindle_ring"),
)
# At matched NEDD1 monomers and gamma supply, vary spindle FAM29A and
# compare centrosomal ring occupancy in l12_nedd1, the primed cohort of
# l12_nedd1_plk and the soluble dimers left for IFT74. Each loaded ring
# holds one tetramer, one FAM29A unit and fourteen gamma equivalents,
# all returned on release.
start: dict[Stock, Quantity] = {scaffold: 0 * U, held: 0 * U, occupied: 0 * U}
