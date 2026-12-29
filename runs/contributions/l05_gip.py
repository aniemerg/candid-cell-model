"""P09681, R-HSA-9023627. Human GIP cleavage in plasma and purified
DPP4 assays (PMID 10102692) motivates GIP(3-42) plus a dipeptide.
Borrow PYY's 1/T hazard at 1 U surface enzyme, not plasma kinetics.
Interpret the existing external ligand pulse as GIP(1-42). Assume
bound GIP is protected and neglect residual truncated ligand binding.
Count intact, receptor-bound and truncated GIP once each. Follow the
existing Gs exchange in GIPR-positive cells at matched total input.
Assume a 2/T cap on free ligand use including receptor capture."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import proportional, share
from runs.contributions.l01_gipr import ligand
from runs.contributions.l02_pyy import enzyme


class GipTruncation(Component):
    source = __doc__
    short: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(ligand, capacity=ceiling * ligand, grant=proportional)
    activity = parameter(1 / (U * T), nonnegative=True)
    cleave = cycle(
        rate=activity * enzyme * ligand,
        per_cycle=[spend(1, ligand), form(1, short), form(1, fragment)], publish_extent=True,
    )


short = cell.stock(cytosol, "external_gip_3_42", U)
fragment = cell.stock(cytosol, "external_gip_dipeptide", U)
reaction = GipTruncation(
    short=short,
    fragment=fragment,
    ligand=ligand,
    enzyme=enzyme,
)
parts: tuple[Component, ...] = (reaction, )
start: dict[Stock, Quantity] = {
    short: 0 * U,
    fragment: 0 * U,
}
