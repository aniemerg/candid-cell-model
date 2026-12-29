"""AJAP1-dependent surface withdrawal in an epithelial EGFR pulse.

Q9UKB5, PMID 14595118 reports shrew-1 association with E-cadherin
complexes in polarized epithelial cells. PMID 19515834 supports
accelerated internalization after EGF stimulation. Use accessible
phospho-EGFR as a signal proxy, without assigning a causal role to
Y1045 itself. Compare ANK3 capture and CTNNB1 import at fixed AJAP1
and varied Cbl recruitment. Both new contacts retain one AJAP1,
one CDH1 and one CTNNB1. Neither consumes EGFR.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l06_ank3 import pair
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_spry2 import receptor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ShrewContact(Component):
    source = (
        "Resolve the unanchored surface fraction. Assume one shrew-1 "
        "per pair, unit capture and 2 T residence as for cadherin. "
        "Assume permissive Src and HER2, 1 U EGFR half-response "
        "and maximal 1/T uptake with 2/T competing access. Keep "
        "complexes together before endosomal sorting."
    )
    adapter: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    contact: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    uptake = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    join = cycle(rate=bind * adapter * cargo,
                 per_cycle=[move(1, cargo, contact), spend(1, adapter)])
    split = cycle(rate=off * contact,
                  per_cycle=[move(1, contact, cargo), form(1, adapter)])
    enter = flow(source=contact, target=internal,
                 rate=uptake * contact * signal / (half + signal), publish_total=True)


adapter, contact, internal = (cell.stock(cytosol, name, U) for name in
                              ("surface_ajap1", "ajap1_cdh1_ctnnb1", "endosomal_ajap1_cdh1_ctnnb1"))
parts: tuple[Component, ...] = (
    ShrewContact(adapter=adapter, cargo=pair, contact=contact, signal=receptor, internal=internal),
    Access(pool=contact).named("ajap1_contact_access"),
)
start: dict[Stock, Quantity] = {adapter: 0 * U, contact: 0 * U, internal: 0 * U}
