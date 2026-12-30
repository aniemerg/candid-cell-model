"""BPNT1 returns AMP and phosphate from adenosine 2-prime,5-prime-bisphosphate.

Keep the 2-prime isomer distinct from the 3-prime product of
sulfotransferases. Occupation removes free BPNT1 from 3-prime PAP
and PAPS hydrolysis. The released 5-prime AMP remains available to
adenylate kinase. The measured affinity for 3-prime PAP is not
assumed to apply to this isomer. No isomer supply is inferred.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l10_nak import phosphate_c as pi
from runs.contributions.l12_bpnt1 import active as enzyme
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion77643(Component):
    source = (
        "RHEA:77643. O95861, PMID 10675562. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    isomer: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    bound_77643: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * isomer,
        per_cycle=[move(1, enzyme, bound_77643), spend(1, isomer)],
    )
    release = cycle(
        rate=off * bound_77643,
        per_cycle=[move(1, bound_77643, enzyme), form(1, isomer)],
    )
    convert = cycle(
        rate=turnover * bound_77643,
        per_cycle=[
            move(1, bound_77643, enzyme),
            form(1, amp),
            form(1, pi),
        ],
        publish_extent=True,
    )


isomer = cell.stock(cytosol, "adenosine_2_5_bisphosphate", U)
bound_77643 = cell.stock(cytosol, "bpnt1_pap25_bound_isomer_77643", U)
parts: tuple[Component, ...] = (
    Conversion77643(
        enzyme=enzyme, isomer=isomer, amp=amp,
        pi=pi, bound_77643=bound_77643,
    ).named("met_bpnt1_pap25_77643"),
    Access(pool=bound_77643, ceiling=4 / T).named("met_bpnt1_pap25_77643_bound_access"),
)
start: dict[Stock, Quantity] = {
    isomer: 0 * U,
    bound_77643: 0 * U,
}
