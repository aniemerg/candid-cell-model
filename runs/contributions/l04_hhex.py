"""Q03014. PMID 12554669 supports PRH/HHEX antagonism of nuclear
eIF4E-dependent cyclin D1 export in myeloid cells. Model only supplied
competent messages. Represent antagonism as exclusive occupation of
an eIF4E binding unit. PMID 28325843 supports nuclear LRPPRC and CRM1
recruitment. Keep nuclear LRPPRC separate from mitochondrial complexes.
Assume rapid LRPPRC return on RanBP2 stripping and delivery of eIF4E
to the existing free cytosolic pool. Follow a single export pulse.

Compare 0 and 1 U HHEX at matched nuclear eIF4E and CCND1 input for
HuR export competition and cytosolic translation. Count each export
complex as one RNA, eIF4E, LRPPRC, XPO1 and Ran. No assignment of new
cyclin D1 to phosphorylated or CDK-bound forms.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_h10_export as cap, l05_cap as binding, l08_cby1 as pore, translation as tr
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class CyclinDelivery(Component):
    source = "Borrow HuR 1 T unit-partner loading and RanBP2 transit, buffering other cofactors."
    factor: Stock = reads_amount(U)
    incoming: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    ran: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    stripped: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * U * U * T), nonnegative=True)
    export = cycle(
        rate=capture * factor * incoming * adaptor * receptor * ran,
        per_cycle=[move(1, incoming, arrived), spend(1, factor), spend(1, adaptor),
                   spend(1, receptor), spend(1, ran)], publish_extent=True,
    )
    strip = cycle(
        rate=pore.route.stripping * scaffold * arrived,
        per_cycle=[move(1, arrived, message), form(1, released), form(1, adaptor), form(1, stripped)],
    )


factor, hhex, held, incoming, adaptor = (
    cell.stock(nucleus, name, U) for name in
    ("mobile_eif4e", "available_hhex", "hhex_eif4e", "exportable_ccnd1", "nuclear_lrpprc")
)
arrived, message, engaged, product, inactive = (
    cell.stock(cytosol, name, U) for name in
    ("crm1_ran_lrpprc_eif4e_ccnd1", "ccnd1_message", "ccnd1_ribosomes", "new_ccnd1", "inactive_ccnd1")
)
parts: tuple[Component, ...] = (
    Access(pool=factor).named("mobile_eif4e_access"),
    binding.CapPartner(cap=factor, partner=hhex, occupied=held).named("hhex_eif4e_capture"),
    CyclinDelivery(factor=factor, incoming=incoming, adaptor=adaptor, receptor=pore.xpo1,
                   ran=pore.ran_gtp, arrived=arrived, scaffold=pore.ranbp2, stripped=pore.stripped,
                   released=cap.factor, message=message),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=product).named("translate_ccnd1"),
    tr.MessageDecay(message=message, inactive=inactive).named("ccnd1_decay"),
    degradation(product, 0.1 / T, source="Assume 10 T soluble lifetime over this pulse."),
)
start: dict[Stock, Quantity] = {
    stock: 0 * U for stock in (factor, hhex, held, incoming, adaptor, arrived, message, engaged, product, inactive)
}
