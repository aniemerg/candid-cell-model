"""An optional endosomal HOPS contact for the HOOK1 form of FHF.

Q9UJC3, PMID 18799622 reports association of Hook proteins and FTS
with HOPS components and a role of FHF in endosomal clustering.
Use HOOK1 for the l11_fhf FHIP1A cohort in this comparison. Treat
assembled endosomal HOPS as optional contact sites separate from
the implicit autophagosomal tether capacity in l11_rab2a.

Vary endosomal contact supply at matched FHF cargo and BICD2 inputs.
Compare motor loading and delivery. Include occupied in both HOPS
and FHF totals along with motor-bound FHF and existing turnover.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l11_fhf import adaptor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HookRetention(Component):
    source = (
        "One FHF per accessible endosomal contact. Assume spatial "
        "separation from waiting motor cargo until release, without "
        "requiring overlapping binding sites. Borrow 1 T unit loading "
        "scale and assume 2 T residence. Bound adaptor protected."
    )
    mobile: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    dock = cycle(rate=binding * mobile * site,
                 per_cycle=[move(1, site, held), spend(1, mobile)])
    release = cycle(rate=off * held,
                    per_cycle=[move(1, held, site), form(1, mobile)])


site = cell.stock(cytosol, "endosomal_hops_contacts", U)
held = cell.stock(cytosol, "hops_hook1_fhf", U)
parts: tuple[Component, ...] = (HookRetention(mobile=adaptor, site=site, held=held),)
start: dict[Stock, Quantity] = {site: 0 * U, held: 0 * U}
