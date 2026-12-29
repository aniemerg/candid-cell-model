"""R-HSA-975629. RDH11 reduces the retinal that CRBP2 is holding.

The record's substrate is not free retinal but RBP2:atRAL, the aldehyde
on CRBP(II), and its product RBP2:atROL. The cell had the enzyme, the
carrier and the free aldehyde, and no complex between them. l11_rdh11
reduces free all-trans retinal to free retinol with NADPH on an ER cohort
of RDH11; l08_rbp2 declares apo-RBP2 and retinol-RBP2 and hands the
alcohol from the carrier straight to LRAT; l10_bco1, with the iron it now
counts, is what makes the aldehyde. The carrier-bound aldehyde is added
here, so the enterocyte route runs on the carrier from the cleavage to
the ester instead of passing through the free pool at the only step
where the record says it does not.

What limits the step, in two places. Apo-RBP2 limits how much aldehyde is
ever presented: with the carrier empty there is no RBP2:atRAL whatever
the free retinal, and that same apo pool is what l08_rbp2 draws for its
LRAT handoff, under the policy declared there, so presentation and
esterification compete for it. That competition is not incidental: the
citation l08_rbp2 carries, PMID 1322170, measures apo-CRBP as a potent
competitive inhibitor of LRAT while apo-CRBP(II) is a poor one, which is
why a free apo-RBP2 pool matters at all here. The second limit is the
free aldehyde itself, which ALDH1A1, ALDH1A2 and ALDH1A3 oxidise toward
retinoate and which l11_rdh11 reduces unbound; that pool had no
allocation policy while several components spent it, so one is added at
its declaration in l08_hsd17b13.

How it affects the next use of the product. The reduction delivers
retinol already on RBP2, which is exactly the form l08_rbp2 presents to
LRAT, measured there at a lower Km than free retinol (0.32 against 0.44
micromolar), so retinoid that comes through the carrier is esterified
more readily than retinoid that reaches LRAT free. The ester it makes is
the single store that l11_cm_retinyl exports on the chylomicron and that
the remnant routes, l08b_hspg_remnant_retinyl, l08b_lrp_remnant_uptake,
l08b_surface_nreh and l08b_ldlr_remnant_retinyl, return to the cell. So
this step decides how much of the cleaved carotene reaches the export
route rather than the retinoate route, and it is where the carrier gets
its say.

Evidence by kind. Measured: PMID 18295589, the record's reference, for
RDH11 acting on the carrier-bound aldehyde, and the RDH11 reductive
kinetics already cited in l11_rdh11, apparent Km 0.23 micromolar NADPH,
with roughly fifty-fold higher reductive than oxidative efficiency.
Borrowed: the reduction itself is the RetinalReduction component of
l11_rdh11 instantiated unchanged on the carrier-bound forms, so it keeps
its 1 U NADPH midpoint, its linear aldehyde term and its one turnover per
T at unit aldehyde and saturating cofactor, and it reads the same ER
RDH11 stock, whose supply and loss stay there. The binding and release
rates, 2/(U T) and 0.5/T, are those l11_rbp1 assumes for retinol on
CRBP1, borrowed for the aldehyde on CRBP2 because no affinity for
RBP2:atRAL is converted here. Assumed: that the two carriers behave
alike, that one aldehyde occupies one carrier, and that the free and
bound aldehyde do not exclude each other on the enzyme, each reduction
being first order in its own substrate, so one RDH11 cohort serves both.
Unknown, not zero: the hepatocyte RDH11 abundance of 1.41e6 copies per
cell and the 84.7 and 92.5 h half-lives in the packet are not converted
to U or to T, and no loss is added, so l11_rdh11 stays the only owner of
its enzyme's turnover.

Compare RBP2-bound retinal, RBP2-bound retinol, the retinyl ester store
and the ALDH1A retinoate route at matched BCO1 and NADPH as apo-RBP2
varies, including zero, which should move the aldehyde between the
carrier and the free routes. Count the retinoid across free aldehyde,
carrier-bound aldehyde, carrier-bound alcohol, free alcohol and the
ester. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_txnrd1 import nadp, nadph
from runs.contributions.l08_hsd17b13 import retinal
from runs.contributions.l08_rbp2 import apo, bound
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_rdh11 import RetinalReduction, enzyme as rdh11
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AldehydePresentation(Component):
    source = (
        "R-HSA-975629 makes RBP2:atRAL the substrate, so the aldehyde "
        "has to reach the carrier. Reversible, one aldehyde per carrier, "
        "on the 2/(U T) binding and 0.5/T release that l11_rbp1 assumes "
        "for retinol on CRBP1; no affinity for the aldehyde on CRBP(II) "
        "is converted here. The carrier is conserved between its apo, "
        "aldehyde and alcohol forms."
    )
    apo: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    binding = parameter(2 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    load = cycle(rate=binding * apo * aldehyde,
                 per_cycle=[spend(1, apo), spend(1, aldehyde), form(1, loaded)])
    unload = cycle(rate=release * loaded,
                   per_cycle=[spend(1, loaded), form(1, apo), form(1, aldehyde)])


class CarrierReduction(RetinalReduction):
    source = (
        "The l11_rdh11 reductive step on the carrier-bound aldehyde of "
        "R-HSA-975629, with every constant unchanged and the same ER "
        "RDH11 cohort read. The free and bound aldehyde are not made to "
        "compete for the enzyme; each reduction is first order in its "
        "own substrate, which overstates one cohort's capacity when both "
        "pools are loaded. PMID 18295589 for the carrier-bound substrate."
    )


# One new stock, the complex the record names. It starts empty, and both
# release and reduction draw it, so it carries one policy here.
loaded = cell.stock(cytosol, "retinal_rbp2", U)
parts: tuple[Component, ...] = (
    AldehydePresentation(apo=apo, aldehyde=retinal,
                         loaded=loaded).named("l08b_rbp2_retinal_presentation"),
    CarrierReduction(enzyme=rdh11, aldehyde=loaded, alcohol=bound, donor=nadph,
                     released=nadp).named("l08b_rbp2_retinal_reduction"),
    Access(pool=loaded).named("l08b_retinal_rbp2_access"),
)
start: dict[Stock, Quantity] = {loaded: 0 * U}
