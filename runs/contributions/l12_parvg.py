"""Q9HBI0. PMC1430247 reports mouse dendritic cell co-precipitation
of gamma-parvin with ILK and PINCH1 and reduced ILK and PINCH1
levels without gamma-parvin in lymphocytes. Transfer assembly to a
conditional human hematopoietic pulse. Infer stable residence, not
a migration phenotype or direct PARVG binding to both partners.

In a myeloid case with PARVB available compare ILK-LIMS2 assembly
and beta-parvin recruitment as PARVG varies. Count one ILK, PINCH1
and gamma-parvin per trimer. No additional actin footprint assigned
without gamma-specific evidence. No loss of scaffold over this pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_rsu1 import ilk, pinch
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GammaParvinAssembly(Component):
    source = (
        "Assume one cooperative encounter at the unit-input "
        "alpha-parvin scale of 1/T and slow 0.1/T dissociation. "
        "Select the unmasked PINCH1 fraction only. No extrapolation "
        "of alpha-parvin ATP or actin contacts."
    )
    scaffold: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.1 / T, nonnegative=True)
    bind = cycle(rate=association * scaffold * adaptor * partner, publish_extent=True,
                 per_cycle=[spend(1, scaffold), spend(1, adaptor), spend(1, partner), form(1, held)])
    leave = cycle(rate=off * held,
                  per_cycle=[spend(1, held), form(1, scaffold), form(1, adaptor), form(1, partner)])


mobile = cell.stock(cytosol, "mobile_parvg", U)
held = cell.stock(cytosol, "ilk_lims1_parvg", U)
parts: tuple[Component, ...] = (
    GammaParvinAssembly(scaffold=ilk, adaptor=pinch, partner=mobile, held=held),
    Access(pool=pinch).named("free_lims1_access"),
)
start: dict[Stock, Quantity] = {mobile: 0 * U, held: 0 * U}
