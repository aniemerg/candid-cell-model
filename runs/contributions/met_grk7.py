"""An outer segment GRK7 cohort can mark an activated pigment once.

PMID 15946941 reports apparent GRK7 assay Km of 1.9 micromolar
rhodopsin and 21.4 micromolar ATP. Use the local 10 micromolar/U
approximation of l06_grk1, including rapid outer segment ATP access.
Allow only an assay-compatible population with access to rod pigment.
This is a conditional substrate comparison, without assuming natural
coexpression. Transfer one ATP phosphate to the first available
threonine. Retain the chromophore. The singly marked receptor can
still activate transducin and is available for further GRK1 marking.
The ATP scale is held fixed in the pigment midpoint sensitivity case.

Use the reported substrate midpoint.
Turnover in 1/T is illustrative. No mapping of T to seconds or
absolute catalytic capacity is inferred. Assume a short conditional
input with effective maturation included in each active site.
Initial amounts of new stocks are unspecified and default to zero.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_rho import excited as substrate
from runs.contributions.l06_grk1 import one as product
from runs.contributions.l10_exchange import adp_c as spent
from runs.contributions.l10_exchange import atp_c as donor
from runs.contributions.l08_dynein2 import cilium
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GRK7Activity(Component):
    source = (
        "Q8WTQ7, RHEA:56552. Use a 0.19 U apparent substrate midpoint "
        "and assume 0.5/T maximum turnover per active site."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    half = parameter(0.19 * U, within=(0.001, 1000))
    donor_half = parameter(2.14 * U, within=(0.001, 1000))
    turnover = parameter(0.5 / T, nonnegative=True)
    convert = cycle(
        rate=turnover * enzyme * substrate / (half + substrate) * donor / (donor_half + donor),
        per_cycle=[move(1, substrate, product), move(1, donor, spent)],
        publish_extent=True,
    )


enzyme = cell.stock(cilium, "outer_segment_active_grk7", U)
parts: tuple[Component, ...] = (
    GRK7Activity(
        enzyme=enzyme, substrate=substrate, product=product, donor=donor, spent=spent,
    ).named("met_grk7_activity"),
    synthesis(enzyme, 0 * U / T, source="Conditional active population without replenishment."),
    degradation(enzyme, 0.1 / T, source="Assume 10 T active residence."),
)
start: dict[Stock, Quantity] = {enzyme: 0 * U}
