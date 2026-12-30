"""A conditional ADH6 population couples cytosolic ethanol to NADH production.

PMID 1755855 reports apparent ethanol Km 28 mM at pH 10 and 25 C.
The 3.2 mM value is for propanol. Borrow the l10_adh1b alcohol scale
of 1 mM/U. This comparison does not establish a physiological pH
correction or active ADH6 abundance. Assume a 1 U NAD+ midpoint,
competent metal sites and initial net oxidation. One two-carbon
aldehyde joins the DERA product for subsequent oxidation. Both ADH1B
and ADH6 consume the same free ethanol. Each ADH6 turnover returns
one NADH to the LDH redox pool. Buffer protons.

Use the reported substrate midpoint.
Turnover in 1/T is illustrative. No mapping of T to seconds or
absolute catalytic capacity is inferred. Assume a short conditional
input with effective maturation included in each active site.
Initial amounts of new stocks are unspecified and default to zero.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_ldh4 import nad as donor
from runs.contributions.l06_ldh4 import nadh as spent
from runs.contributions.l10_adh1b import ethanol as substrate
from runs.contributions.l10_dera import aldehyde as product
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ADH6Activity(Component):
    source = (
        "P28332, RHEA:10736. Use a 28 U apparent substrate midpoint "
        "and assume 1/T maximum turnover per active site."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    half = parameter(28 * U, within=(0.001, 1000))
    donor_half = parameter(1 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    convert = cycle(
        rate=turnover * enzyme * substrate / (half + substrate) * donor / (donor_half + donor),
        per_cycle=[move(1, substrate, product), move(1, donor, spent)],
        publish_extent=True,
    )


enzyme = cell.stock(cytosol, "active_adh6", U)
parts: tuple[Component, ...] = (
    ADH6Activity(
        enzyme=enzyme, substrate=substrate, product=product, donor=donor, spent=spent,
    ).named("met_adh6_activity"),
    synthesis(enzyme, 0 * U / T, source="Conditional active population without replenishment."),
    degradation(enzyme, 0.02 / T, source="Assume 50 T active residence."),
)
start: dict[Stock, Quantity] = {enzyme: 0 * U}
