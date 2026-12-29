"""Finite ER VAPB sites shared by two endosomal tethers.

O95292, PMID 24105263 supports contact formation by STARD3 or
STARD3NL. PMID 33124732 supports phospho-S209 STARD3 binding to
VAPB. PMID 12393907 identifies STARD3NL as lacking a START domain.
Assign the constitutive l11_stard3 contact to other VAP supply in
this comparison. Resolve an additional VAPB-only cohort with distinct
endosomal inputs. Compare SOAT1 access and late sterol at matched ER
sterol and VAPB with varying STARD3NL. Include both contacts in VAPB
site totals and one retained phosphate in each STARD3 state.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_stard3 import SterolContact, cholesterol, late
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class VapContact(Component):
    source = (
        "One exposed VAPB MSP site per competent tether. Assume equal "
        "1 T encounters at unit inputs and 2 T residence, short versus "
        "the background 20 T turnover. Keep endosomal and ER sites "
        "indexed at their cytosolic faces. Ignore protein turnover "
        "during this pulse without mapping hepatocyte hours to T."
    )
    site: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    contact: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    tether = cycle(rate=bind * site * partner,
                   per_cycle=[move(1, site, contact), spend(1, partner)])
    release = cycle(rate=off * contact,
                    per_cycle=[move(1, contact, site), form(1, partner)])


site, donor, other, bridge, held = (cell.stock(cytosol, name, U) for name in (
    "er_vapb_sites", "late_stard3_ps209", "late_ready_stard3nl", "vapb_stard3_ps209", "vapb_stard3nl",
))
parts: tuple[Component, ...] = (
    Access(pool=site).named("vapb_site_access"),
    VapContact(site=site, partner=donor, contact=bridge).named("vapb_stard3"),
    VapContact(site=site, partner=other, contact=held).named("vapb_stard3nl"),
    SterolContact(complex=bridge, er=cholesterol, late=late).named("vapb_sterol_exchange"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (site, donor, other, bridge, held)}
