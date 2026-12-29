"""ER boundary proghrelin. Q96T53 GO:0016412 (IEA).

Human TT cell work PMC2359796 supports distinct acylated and unmodified
outputs. Use one cytosolic octanoyl-CoA per transfer and return CoA to
l01_naa80. Matrix octanoyl-CoA is inaccessible across this boundary.
Count prohormone equivalents delivered to Golgi, without predicting
further processing. Assume identical COPII access for both cohorts.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions import l11_copii as coat
from runs.contributions.l01_naa80 import coa
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class GhrelinAcylation(Component):
    source = (
        "Assume low substrate activity of 0.9/(U² T), matching the "
        "unmodified export request at unit donor, enzyme and coat. "
        "Proportional access limits combined processing to 3 U/T."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    capacity = parameter(3 * U / T, nonnegative=True)
    access = share(precursor, capacity=capacity, grant=proportional)
    activity = parameter(0.9 / (U * U * T), nonnegative=True)
    attach = cycle(rate=activity * enzyme * donor * precursor,
                   per_cycle=[move(1, donor, spent), move(1, precursor, modified)], publish_extent=True)


enzyme = cell.stock(cytosol, "er_mboat4", U)
donor = cell.stock(cytosol, "octanoyl_coa", U)
plain, acyl = (
    tuple(cell.stock(cytosol, "proghrelin_" + form + "_" + stage, U)
          for stage in ("er", "copii", "outbound", "golgi"))
    for form in ("plain", "acyl")
)
route = GhrelinAcylation(enzyme=enzyme, donor=donor, spent=coa, precursor=plain[0], modified=acyl[0])
parts: tuple[Component, ...] = (
    route,
    synthesis(enzyme, 0.1 * U / T, source="Assume balanced ER delivery at 1 U."),
    degradation(enzyme, 0.1 / T, source="Assume 10 T active lifetime."),
    *(coat.Budding(cargo=a, capacity=coat.free, loaded=b, outbound=c, arrived=d).named(
        "export_" + a.key.replace(".", "_")) for a, b, c, d in (plain, acyl)),
)
# No added substrates in the baseline.
start: dict[Stock, Quantity] = {s: 0 * U for s in (*plain, *acyl, donor)}
start[enzyme] = 1 * U
