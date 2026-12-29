"""ST3GAL3 partitions sialic acid between type 1 and type 2 glycopeptides.

Compare ST8SIA3 extension as type 1 ends arrive. Add both new forms
to secretory peptide totals, one CMP returned per transfer.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l03_dystroglycan import golgi_stock, cmp
from runs.contributions.l06_st6galnac2 import donor
from runs.contributions.l11_b3galt2 import product
from runs.contributions.l11_b4galt1 import processed
from runs.contributions.l11_st8sia3 import mono, TerminalAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SialylChoice(Component):
    source = (
        "Q11203 RHEA:52316. doi:10.1038/s41467-022-29867-4 human milk "
        "glycan network, transfer type 1 preference qualitatively to "
        "exposed glycopeptide ends. Assume 2:1 binding weight, 1 U type 2 "
        "half saturation, match ST3GAL4 at 1 U type 2 alone and unit "
        "donor and enzyme. Buffer H+. Allow 2 T for type 1 exit."
    )
    enzyme: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    capped: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    preference = parameter(2, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    transfer = parameter(2 / (U * T), nonnegative=True)
    dispatch = parameter(0.5 / T, nonnegative=True)
    _rate = transfer * enzyme * sugar / (half + preference * first + second)
    cap = cycle(rate=_rate * preference * first,
                per_cycle=[move(1, first, capped), move(1, sugar, released)], publish_extent=True)
    prime = cycle(rate=_rate * second,
                  per_cycle=[move(1, second, primed), move(1, sugar, released)], publish_extent=True)
    secrete = flow(source=capped, target=outside, rate=dispatch * capped, publish_total=True)


active = golgi_stock("active_st3gal3")
capped = golgi_stock("glycopeptide_23_sialyl_type1")
outside = cell.stock(cytosol, "secreted_glycopeptide_23_sialyl_type1", U)
parts: tuple[Component, ...] = (
    TerminalAccess(sites=product).named("type1_glycopeptide_access"),
    SialylChoice(enzyme=active, sugar=donor, released=cmp, first=product, second=processed,
                 capped=capped, primed=mono, outside=outside),
    synthesis(active, 0 * U / T, source="Optional Golgi ST3GAL3 pulse."),
    degradation(active, 0.05 / T, source="Assume 20 T lifetime as for ST3GAL4."),
)
start: dict[Stock, Quantity] = {active: 0 * U, capped: 0 * U, outside: 0 * U}
