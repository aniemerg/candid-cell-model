"""R03 Q96HY7 614545 (IDA, RHEA:69576), 614554-56 (matrix).
https://pmc.ncbi.nlm.nih.gov/articles/PMC7890914/ distinguishes human
thiamin diphosphate-bound DHTKD1 from overall OADH complex turnover.
DLST lipoyl disulfide accepts the first reducing equivalents. DLD passes
them to NAD+ only after glutaryl transfer to CoA. Buffer H+, assume bound
FAD and follow a finite dedicated DLST arm cohort over the pulse.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_pdk4 import coa
from runs.contributions.l03_oxidation import nad, nadh
from runs.contributions.l10_idh3 import co2
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class OxoadipateCycle(Component):
    source = (
        "Q96HY7 GO:0160166. Assume unsaturated encounters on the 1 T "
        "scale at unit pools. Transfer activity resides in acylated DLST "
        "itself. No independent NAD reduction by DHTKD1."
    )
    e1: Stock = reads_amount(U)
    e3: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    acylated: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    renewal = parameter(1 / (U * U * T), nonnegative=True)
    decarboxylate = cycle(
        rate=capture * e1 * substrate * oxidized,
        per_cycle=[spend(1, substrate), spend(1, oxidized), form(1, gas), form(1, acylated)],
        publish_extent=True,
    )
    release = cycle(rate=transfer * acylated * free,
                    per_cycle=[spend(1, acylated), spend(1, free), form(1, product), form(1, reduced)],
                    publish_extent=True)
    regenerate = cycle(rate=renewal * e3 * reduced * acceptor,
                       per_cycle=[spend(1, reduced), spend(1, acceptor), form(1, donor), form(1, oxidized)],
                       publish_extent=True)


active = cell.stock(matrix, "thdp_dhtkd1", U)
dld = cell.stock(matrix, "oadh_dld", U)
substrate = cell.stock(matrix, "oxoadipate", U)
glutaryl = cell.stock(matrix, "glutaryl_coa", U)
oxidized, acylated, reduced = (
    cell.stock(matrix, "oadh_dlst_" + name, U) for name in ("disulfide", "glutaryl", "dithiol")
)
route = OxoadipateCycle(e1=active, e3=dld, substrate=substrate, gas=co2,
                        oxidized=oxidized, acylated=acylated, reduced=reduced, free=coa,
                        product=glutaryl, acceptor=nad, donor=nadh)
parts: tuple[Component, ...] = (route, *(
    part for enzyme in (active, dld) for part in (
        synthesis(enzyme, 0.05 * U / T, source="Assume balanced import and cofactor loading."),
        degradation(enzyme, 0.05 / T, source="Borrow illustrative PDK4 20 T lifetime."),
    )
))
# One unit of initially oxidized DLST arms awaits a substrate pulse.
start: dict[Stock, Quantity] = {
    active: 1 * U, dld: 1 * U, substrate: 0 * U, glutaryl: 0 * U,
    oxidized: 1 * U, acylated: 0 * U, reduced: 0 * U,
}
