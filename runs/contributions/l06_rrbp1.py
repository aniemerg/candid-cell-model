"""Q9P2E9, PMID 22156060. Resolve p180-supported ER polysome
assembly on TENT5A-eligible collagen messages in a secretory context.
Compare pro-alpha1(I):pro-alpha2(I) availability and competing
soluble cargo at fixed SEC61 supply. Each anchored message holds
one RRBP1 site. Each extra initiation reserves one channel and
one ribosome through chain release. Reuse the 2:1 assembly step.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_tent5a import first, second
from runs.contributions.l06_secretory import LuminalTransit, site, free
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CollagenAnchor(Component):
    source = (
        "Assume one effective p180 site per template and rapid repeated "
        "starts during a 2 T residence. Capture at unit sites in 1 T. "
        "Assume decay after release only. Fixed ER receptor cohort."
    )
    receptor: Stock = reads_amount(U)
    template: Stock = reads_amount(U)
    attached: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=binding * receptor * template,
                 per_cycle=[move(1, template, attached), spend(1, receptor)])
    release = cycle(rate=off * attached, per_cycle=[move(1, attached, template), form(1, receptor)])


class CollagenTransit(LuminalTransit):
    source = (
        "PMID 22156060. Assume twice basal loading at unit channels "
        "and 1 T translocation, without measuring individual polysome "
        "sizes. Channel commitment outlasts any template detachment."
    )


rrbp1 = cell.stock(cytosol, "er_rrbp1_sites", U)
parts: tuple[Component, ...] = (Access(pool=rrbp1).named("rrbp1_access"),)
start: dict[Stock, Quantity] = {rrbp1: 0 * U}
for gene, cohort in (("col1a1", first), ("col1a2", second)):
    attached = cell.stock(cytosol, "rrbp1_" + gene, U)
    engaged = cell.stock(cytosol, "sec61_80s_" + gene, U)
    parts += (
        Access(pool=cohort[1]).named(gene + "_message_access"),
        CollagenAnchor(receptor=rrbp1, template=cohort[1], attached=attached).named(gene + "_anchor"),
        CollagenTransit(template=attached, channel=site, ribosome=free, complex_=engaged,
                        lumen=cohort[4], initiation=2 / (U * U * T)).named(gene + "_transit"),
    )
    start.update({attached: 0 * U, engaged: 0 * U})
