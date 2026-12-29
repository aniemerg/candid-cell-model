"""R-HSA-174224, dissociation of CDC20 from the APC/C. l09_fzr1 lumps
this into its coactivator switch, where losing CDC20 and gaining FZR1
are one irreversible step, so a competent APC/C:CDC20 complex can only
give up its coactivator if FZR1 is there to take the place. Now that
the coactivator-free core is contested (l06_apc_fzr1), the plain
dissociation matters: it is how a core becomes free again without
FZR1 present.

The pool depleted is the competent APC/C:CDC20 of l09_securin, which
tags securin and early cyclin B. Where the released material acts
again: the core returns to the coactivator-free pool of l09_cdc27,
where CDC20 loading, APC1 loop priming and direct Cdh1 loading all draw
on it, and CDC20 returns to the checkpoint-available pool of
l08_mad1l1, where it can be loaded onto another core or held in the
mitotic checkpoint complex (l08_mad2l1). So the same two partners can
re-form the complex, which is what makes this reversible rather than
the one-way exchange.

Count one core and one CDC20 per competent complex, as l09_cdc27 does
when it forms them.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l08_mad1l1 import cdc20
from runs.contributions.l09_cdc27 import ready
from runs.contributions.l09_securin import active


class CoactivatorRelease(Component):
    source = (
        "R-HSA-174224 with PMID 22084091 as its reference, as recalled "
        "and not re-read here: CDC20 leaves the APC/C as mitosis ends, "
        "with its own degradation and the rising Cdh1 both involved. "
        "No off-rate is reported. Assumed: 0.1/T dissociation, a tenth "
        "of the 1/(U T) loading rate this cell uses for either "
        "coactivator at unit partner, so the complex is stable but not "
        "permanent, and no phosphorylation or checkpoint gate on the "
        "release, which the l09_fzr1 switch also leaves out. That rate "
        "is the replaceable part. Degradation of the released CDC20 "
        "stays with the disposal route in l09_fzr1, which counts a "
        "displaced pool of its own, so this release returns CDC20 to "
        "the pool that can rebind instead."
    )
    complex_: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    coactivator: Stock = reads_amount(U)
    release = parameter(0.1 / T, nonnegative=True)
    dissociate = cycle(rate=release * complex_,
                       per_cycle=[spend(1, complex_), form(1, core), form(1, coactivator)],
                       publish_extent=True)


# No new stock. The competent complex keeps its owner (l09_securin) with
# the one policy on it in l09_fzr1, the core keeps l09_cdc27 with the
# policy added there, and checkpoint-available CDC20 keeps l08_mad1l1.
parts: tuple[Component, ...] = (
    CoactivatorRelease(complex_=active, core=ready,
                       coactivator=cdc20).named("l06_cdc20_apc_release"),
)
start: dict[Stock, Quantity] = {}
