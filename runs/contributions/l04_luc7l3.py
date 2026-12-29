"""PMC11842720 Fig 3. Human minigene results support LUC7L
and LUC7L2 promoting the LUC7L poison exon and LUC7L3 repressing
it. Track the paralog-sensitive fraction only. Assume alternative
commitments via competent nuclear factors with U1 permissive.
No spontaneous resolution of this supplied cohort. Collapse return
of translated LUC7L to the nucleus into protein completion.

Compare 0 and 1 U LUC7L3 at fixed LUC7L2 and precursor. Follow
UPF1 demand and LUC7L renewal. Count one RNA through any bound
state, either resolved state, TAP carriage and delivery. Include
one paralog in each commitment and return it at resolution.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_adar2 as export, l04_smg1 as nmd, translation as tr
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.expression_inventory import cytosol
from runs.protein_turnover import degradation


class LucChoice(Component):
    source = "Borrow 1 T unit capture and 1 T resolution from hnRNP L. Equal capture assumed."
    factor: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    processing = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * factor * precursor,
                 per_cycle=[move(1, precursor, held), spend(1, factor)])
    resolve = cycle(rate=processing * held,
                    per_cycle=[move(1, held, product), form(1, factor)], publish_extent=True)


one, two, three, precursor, a, b, c, poison, coding, short, long = nuclear = tuple(
    cell.stock(nucleus, name, U) for name in (
        "available_luc7l", "available_luc7l2", "available_luc7l3", "luc7l_precursor",
        "luc7l_self_bound", "luc7l_luc7l2", "luc7l_luc7l3", "luc7l_poison", "luc7l_coding",
        "tap_luc7l_poison", "tap_luc7l_coding",
    )
)
message, engaged, inactive = cyt = tuple(
    cell.stock(cytosol, name, U) for name in ("luc7l_message", "luc7l_ribosomes", "luc7l_inactive")
)
parts: tuple[Component, ...] = (
    Access(pool=precursor).named("luc7l_precursor_access"),
    Access(pool=one).named("luc7l_factor_access"),
    *(LucChoice(factor=factor, precursor=precursor, held=held, product=product).named(name)
      for factor, held, product, name in (
          (one, a, poison, "luc7l_self"), (two, b, poison, "luc7l2_cross"), (three, c, coding, "luc7l3_cross"),
      )),
    export.HostDelivery(nuclear=poison, receptor=export.tap.pair, loaded=short,
                        message=nmd.qualifying).named("luc7l_nmd_export"),
    export.HostDelivery(nuclear=coding, receptor=export.tap.pair, loaded=long,
                        message=message).named("luc7l_export"),
    tr.MessageDecay(message=message, inactive=inactive).named("luc7l_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=one).named("luc7l_translation"),
    degradation(one, 0.05 / T, source="Borrow 20 T free lifetime from hnRNP L."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear, *cyt)}
