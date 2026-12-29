"""R-HSA-2395768. LPL on GPIHBP1 cuts the particle the activator rides on.

The record hydrolyses the triacylglycerol of a mature chylomicron with
GPIHBP1 and LPL as the catalyst group and the particle's own
apolipoproteins, apoA-IV, apoB, apoC-II and apoC-III, written on both
sides. Three pieces of that are already here and were not joined.
l02_lpl hydrolyses an extracellular triolein pool and says in its own
first lines that it takes an unprotected cohort, excluding
GPIHBP1-bound material; l08_gpihbp1_lpl then supplies the platform that
l02_lpl excluded, GPIHBP1 with heparan sulfate carrying one LPL dimer;
and l08b_chylomicron_maturation moves apoC-II, the lipase activator,
from the HDL reservoir onto the secreted apoB48 particle. Nothing let
the activator on the particle license a lipase.

Why this matters, and what it repairs. l06_apoc2 licenses LPL from the
free apoC-II pool, with no particle in the picture.
l08b_chylomicron_maturation says plainly what that costs: moving the
activator onto the particle withdraws it from the free pool and so slows
lipolysis there, while in the body the activator on the particle is
exactly what licenses the lipase at that particle's surface, which is
why the triglyceride-rich fraction gains it before lipolysis. This file
is the route it named as the fix. The particle-held apoC-II now drives
hydrolysis on the platform-held lipase, so maturation speeds lipolysis
through this component while still slowing the free-pool route in
l06_apoc2, and the comparison between the two is the point rather than a
contradiction.

How it changes the eligible substrate downstream. Each turn takes one
triolein to one monoolein and two free fatty acids on the extracellular
pools of l02_lpl and l08_fatp4, so the acid that FATP1, FATP4 and FATP6
take up and that ACSL1 ligates rises with the activator on the particle.
Triolein is the pool l06_apoc2 also cuts, under the policy it placed
there, so the two licensing routes compete for the same substrate.

Evidence by kind. Measured, or asserted by the record's references
(PMID 8728311, PMID 1279089, PMID 16200213, PMID 3942763): that LPL
hydrolyses chylomicron triacylglycerol and that GPIHBP1 and the
particle's apoC-II belong to the step. Borrowed: every constant. The
2/T turnover at unit licensed lipase and the 1 U triolein midpoint are
l06_apoc2's, taken there from the l02_lpl permissive rate and the 1 U
triolein scale of PMID 2663075, so the two routes cut on one scale.
Assumed: a 1 U half response to particle-held activator, the
unit-occupancy convention of these files, and that one platform-held
dimer is licensed by activator on any particle rather than only by
activator on the particle it is cutting; the particle and the lipase are
not paired into a complex here, which is what this effective form
absorbs. Unknown, not zero: no rate for the particle-anchored reaction
is reported, and the ANGPTL inhibition that l02_lpl and l06_apoc2 carry
for their cohorts is not applied to the platform-held dimer, since
l08_gpihbp1_lpl treats that form as protected.

Material. Both catalysts are read and retained: the platform-held dimer
stays with l08_gpihbp1_lpl, which owns its capture and its release, and
the particle-held activator stays with l08b_chylomicron_maturation,
which owns its transfer back to HDL. Neither is consumed here, so no
new draw is added to either and no allocation policy changes. Water is
buffered and the glycerol backbone is followed only as far as monoolein,
as l02_lpl does.

Compare triolein, monoolein, external fatty acid and FATP uptake at
matched LPL and GPIHBP1 as the particle-held apoC-II varies, including
zero, and against the free-pool route of l06_apoc2 with the activator
moved onto the particle, which should slow that one while this one
speeds up. Count two fatty acids and one monoolein per triolein cut.
Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_lpl import monoolein, triolein
from runs.contributions.l08_fatp4 import outside as fatty
from runs.contributions.l08_gpihbp1_lpl import complexed
from runs.contributions.l08b_chylomicron_maturation import on_particle_c2


class ParticleLipolysis(Component):
    source = (
        "R-HSA-2395768 with GPIHBP1 and LPL as the catalyst group and "
        "the particle's apoC-II as the activator. Borrow the 2/T "
        "turnover at unit licensed lipase and the 1 U triolein midpoint "
        "of l06_apoc2, and assume a 1 U half response to particle-held "
        "activator. Both the platform-held dimer and the activator are "
        "read and retained; the particle and the lipase are not paired "
        "into a complex, which this effective form absorbs. No ANGPTL "
        "inhibition is applied to the protected platform form."
    )
    lipase: Stock = reads_amount(U)
    activator: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    remaining: Stock = reads_amount(U)
    fatty: Stock = reads_amount(U)
    turnover = parameter(2 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    cut = cycle(
        rate=turnover * lipase * activator / (half + activator) * lipid / (1 * U + lipid),
        per_cycle=[move(1, lipid, remaining), form(2, fatty)],
        publish_extent=True,
    )


# No new stock: the platform-held lipase, the particle-held activator and
# all three lipid pools are declared elsewhere, so nothing starts here.
parts: tuple[Component, ...] = (
    ParticleLipolysis(lipase=complexed, activator=on_particle_c2, lipid=triolein,
                      remaining=monoolein, fatty=fatty).named("l08b_lpl_particle_lipolysis"),
)
start: dict[Stock, Quantity] = {}
