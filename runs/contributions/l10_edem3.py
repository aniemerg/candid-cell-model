"""R-HSA-6782685. Follow the l02_man1b1 M8B → M7A branch.

PMID 34698634 (purified human EDEM3 or EDEM1) and PMC6036223 support
smaller degradation signals. Assume the shared trimmed client is M7A
before capture. Either enzyme can continue to M6 then M5, releasing
one mannose per cut with water buffered. Effective active stocks include
maturation and redox partners. Borrow 1/(U T) per cut from MannoseCut.
Count seven, six or five mannoses per free client plus released sugar
until lectin capture, where the existing bound pools lose glycan detail.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_man1b1 import er_sugar
from runs.contributions.l02_os9 import GlycanAccess, client, on_os9, on_xtp3b, os9, xtp3b
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FurtherTrimming(Component):
    source = "Assume equal efficiency per active unit on both remaining alpha-1,2 linkages."
    one: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    before: Stock = reads_amount(U)
    after: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    trim = cycle(rate=k * (one + three) * before,
                 per_cycle=[spend(1, before), form(1, after), form(1, sugar)],
                 publish_extent=True)


class Capture(Component):
    source = "Assume l02_os9 capture coefficient for each exposed determinant, no isomer preference."
    glycan: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=k * glycan * site,
                 per_cycle=[spend(1, glycan), spend(1, site), form(1, bound)],
                 publish_extent=True)


one = cell.stock(cytosol, "er_active_edem1", U)
three = cell.stock(cytosol, "er_active_edem3", U)
m6 = cell.stock(cytosol, "er_m6_lectin_client", U)
m5 = cell.stock(cytosol, "er_m5_lectin_client", U)
parts: tuple[Component, ...] = (
    *(FurtherTrimming(one=one, three=three, before=a, after=b, sugar=er_sugar).named(name)
      for a, b, name in ((client, m6, "edem_to_m6"), (m6, m5, "edem_to_m5"))),
    *(Capture(glycan=g, site=s, bound=b).named(f"{label}_{size}_capture")
      for g, size in ((m6, "m6"), (m5, "m5"))
      for s, b, label in ((os9, on_os9, "os9"), (xtp3b, on_xtp3b, "xtp3b"))),
    *(GlycanAccess(client=g).named(f"{name}_availability")
      for g, name in ((m6, "m6"), (m5, "m5"), (os9, "os9"), (xtp3b, "xtp3b"))),
    *(synthesis(e, 0.05 * U / T, source="Assume half the total 1 U activity per isoform.")
      for e in (one, three)),
    *(degradation(e, 0.1 / T, source="Assume 10 T lifetime as for EDEM2.") for e in (one, three)),
)
start: dict[Stock, Quantity] = {one: 0.5 * U, three: 0.5 * U, m6: 0 * U, m5: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_edem3 = measured_lifetime("EDEM3", three)
parts = life_edem3.renew(parts)
start.update(life_edem3.start)
