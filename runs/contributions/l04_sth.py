"""PMID 16186110. Human tau reporter coexpression supports
enhanced exon 10 inclusion with Saitohin and PRDX6 together.
Use their interaction as a conditional signal. Intervening nuclear
mechanism unknown. Do not move cytosolic complex onto RNA. Assume
reduced PRDX6 can bind, leaving less free for peroxide turnover.
No allele or cell-type effect size inferred.

Compare matched MAPT, U1 and PRDX6 with different STH pulses for
4R delivery and oxidized PRDX6. Count bound PRDX6 and STH in their
respective totals. Each extra inclusion returns the existing U1
and removes one engaged RNA just like the baseline choice.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions import l05_prdx6 as redox, l08_srsf11 as tau
from runs.contributions.l05_cap import CapPartner
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SthResponse(Component):
    source = "Assume 1 U half response and at most one extra basal hazard, preserving SRSF11 repression."
    pair: Stock = reads_amount(U)
    repressor: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    include = cycle(
        rate=tau.choice.basal * engaged * pair / (half + pair)
             * tau.choice.half / (tau.choice.half + repressor),
        per_cycle=[move(1, engaged, product), form(1, particle)], publish_extent=True,
    )


sth = cell.stock(cytosol, "free_saitohin", U)
pair = cell.stock(cytosol, "sth_prdx6", U)
parts: tuple[Component, ...] = (
    # Assume 1 T unit binding and 2 T residence for a 1:1 pair.
    CapPartner(cap=sth, partner=redox.active, occupied=pair, association=1 / (U * T)).named("sth_binding"),
    SthResponse(pair=pair, repressor=tau.factor, engaged=tau.engaged, particle=tau.free_u1, product=tau.four),
)
start: dict[Stock, Quantity] = {sth: 0 * U, pair: 0 * U}
