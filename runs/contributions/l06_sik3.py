"""Vary cytosolic SIK3 at fixed SIK1 and compare nuclear HDAC4
available for MEF2A-associated repression. Track the shuttling free
scaffold separately from the SIK1-generated phospho-Ser246 form.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l07_hdac4 import scaffold
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class Sik3Exclusion(Component):
    source = (
        "Q9Y2K2 PMID 23393134 class IIa HDAC localization in cell "
        "assays. SIK3 can promote exclusion independently of catalytic "
        "activity and 14-3-3. Use effective export proportional to "
        "cytosolic SIK3 in the dilute limit. No ATP transfer or direct "
        "complex asserted. Assume unit-input export in 1 T as for "
        "SIK1, 2 T return and no export of promoter-bound scaffold. "
        "Transfer to SLC2A4 context is conditional."
    )
    regulator: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    excluded: Stock = reads_amount(U)
    outward = parameter(1 / (U*T), nonnegative=True)
    inward = parameter(0.5 / T, nonnegative=True)
    export = flow(source=nuclear, target=excluded, rate=outward * regulator * nuclear, publish_total=True)
    recover = flow(source=excluded, target=nuclear, rate=inward * excluded, publish_total=True)


regulator = cell.stock(cytosol, "cytosolic_sik3", U)
excluded = cell.stock(cytosol, "sik3_excluded_hdac4", U)
parts: tuple[Component, ...] = (
    synthesis(regulator, 0 * U/T, source="Optional cytosolic SIK3 input."),
    degradation(regulator, 0.1/T, source="Borrow SIK1 lifetime of 10 T."),
    Sik3Exclusion(regulator=regulator, nuclear=scaffold, excluded=excluded),
)
start: dict[Stock, Quantity] = {regulator: 0 * U, excluded: 0 * U}
