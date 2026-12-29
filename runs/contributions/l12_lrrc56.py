"""Reactome 99 R-HSA-9993579. Human-cell interaction of LRRC56
with IFT88 reported in doi:10.1038/s41431-019-0404-7 (LRRC56 abstract).
Use the same optional basal IFT88-bearing sites as DNAAF1. Assume
exclusive access during loading, with release before launch. The
interaction alone does not establish transport or common binding sites.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l11_cplane import slots
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LRRC56Loading(Component):
    source = (
        "Borrow l12_dnaaf1 encounter and departure hazards at unit "
        "inputs for neutral competition in a motile cilium pulse. One "
        "LRRC56 per site, with an assumed joint ceiling of 1/T."
    )
    site: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    limit = parameter(1 / T, nonnegative=True)
    access = share(site, capacity=limit * site, grant=proportional)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    dock = cycle(rate=capture * site * ligand,
                 per_cycle=[move(1, site, bound), spend(1, ligand)], publish_extent=True)
    leave = cycle(rate=release * bound, per_cycle=[move(1, bound, site), form(1, ligand)])


ligand = cell.stock(cytosol, "lrrc56", U)
bound = cell.stock(cytosol, "lrrc56_ift88_site", U)
loading = LRRC56Loading(site=slots, ligand=ligand, bound=bound)
parts: tuple[Component, ...] = (loading,)
# Free slots + bound + l12_dnaaf1.engaged is conserved.
start: dict[Stock, Quantity] = {ligand: 0 * U, bound: 0 * U}
