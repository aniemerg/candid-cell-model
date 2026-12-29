"""R-HSA-9018017, RB1 binds and inhibits E2F:DP complexes. l07_e2f
already masks promoter-bound E2F3:DP1 with RB1 and says so: RB1 masks
activation there without evicting the DNA-bound factor. The Reactome
reaction is the other one, the soluble complex, which this adds: RB1
and free E2F3:DP1 form a counted 1:1 complex off DNA.

The free partner that becomes limiting is available RB1 (l07_e2f),
shared with promoter masking there, TRIP230 (l07_trip11_rb), the RUNX2
pairings (l04_runx2_rb1, l04_col1a1_runx2_rb1) and the TFAP2A and
AP-2 routes. Free E2F3:DP1 is depleted in the same step, so the
competing reaction that sees it is promoter occupancy in l07_e2f, and
downstream the CDC6 output of l04_cdc6, the NOTCH comparison of
l05_notch_e2f and Tip60 recruitment.

Release here is by phosphorylation, as for the masked promoter pool:
cyclin E1-CDK2 marks RB1 in the soluble complex, which returns the
factor and sends RB1 to the refractory pool of l04_cdk2. One ATP per
release, earlier modifications implicit, as in that module.

A single effective 1:1 complex stands for RB1 with E2F1, E2F2 or E2F3
and either DP; only the E2F3:DP1 set exists in this cell, so no
isoform preference is implied. Cyclin D-CDK4 release of this pool is
left out, not set to zero: l10_ccnd2 applies that kinase to the
RB1-FOXM1c pool instead.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l04_cdk2 as cdk2, l07_e2f as e, l10_exchange as energy
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class SolubleMasking(Component):
    source = (
        "PMID 1828392 and PMID 1828393 (1991, human cells) RB1 binds "
        "E2F and blocks its transactivation; PMID 8246996 (1993) "
        "resolves the contacts, as recalled and not re-read here. "
        "Reactome R-HSA-9018017 counts one RB1 per E2F:DP complex in "
        "the nucleoplasm. No affinity or rate is reported. Borrowed: "
        "the 1/(U T) masking and 0.5/T release of the promoter-bound "
        "pool in l07_e2f, so soluble and DNA-bound masking have the "
        "same scales. Assumed: the complex binds no DNA while held, "
        "which is how inhibition is represented."
    )
    rb: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    masking = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    mask = cycle(rate=masking * rb * factor,
                 per_cycle=[spend(1, rb), spend(1, factor), form(1, held)])
    unmask = cycle(rate=release * held,
                   per_cycle=[spend(1, held), form(1, rb), form(1, factor)])


class SolubleRelease(Component):
    source = (
        "Borrowed from RBRelease in l04_cdk2: 1/(U U T) at unit enzyme "
        "and ATP, one ATP per release with earlier modifications "
        "implicit, and the released RB1 joining the refractory pool "
        "that stays unavailable over a short run. Assumed: the "
        "soluble complex is as good a substrate as the masked "
        "promoter. CDK2 is retained."
    )
    enzyme: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    refractory: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    phosphorylate = cycle(
        rate=activity * enzyme * atp * held,
        per_cycle=[spend(1, held), spend(1, atp), form(1, factor), form(1, refractory),
                   form(1, adp)],
        publish_extent=True,
    )


# Owned here: the soluble RB1:E2F3:DP1 complex, spent by both steps, so
# it carries its policy here. Available RB1, free E2F3:DP1, cyclin
# E1-CDK2, the refractory RB1 pool and the nucleotides keep their owners
# and their one policy each (available_rb1_access in l07_tfap2a,
# e2f3_dp1_access in l05_notch_e2f, the CDK2 and exchange files).
held = cell.stock(nucleus, "rb1_e2f3_dp1", U)
parts: tuple[Component, ...] = (
    SolubleMasking(rb=e.rb1, factor=e.factor, held=held).named("l06_rb1_e2f3_soluble_masking"),
    SolubleRelease(enzyme=cdk2.active, held=held, factor=e.factor, refractory=cdk2.inactive_rb,
                   atp=energy.atp_c, adp=energy.adp_c).named("l06_rb1_e2f3_soluble_release"),
    Access(pool=held).named("l06_rb1_e2f3_soluble_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
