"""Finite bradykinin pulse in a CPM-positive cell.

P14384, PMID 18187413 (cell surface kinin processing, including endothelial
cells). CPM releases terminal Arg and leaves des-Arg9-bradykinin. B1
signaling is outside this pulse. The 57 uM packet value lacks a specific
kinin assignment here. Assume half-rate at 1 U and turnover 1/T.
Use the CAT1 bath and B2 surface convention for extracellular stocks.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_bdkrb2 import occupied
from runs.contributions.l08_cat1 import bath
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class KininPartition(Component):
    source = (
        "PMID 18187413. Assume capture at 1/(U T) traps ligand through "
        "B2 uncoupling. Count free, occupied, uncoupled and clipped forms "
        "together for kinin balance. Solvent buffered."
    )
    active: Stock = reads_amount(U)
    intact: Stock = reads_amount(U)
    truncated: Stock = reads_amount(U)
    arg: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    trim = cycle(
        rate=turnover * active * intact / (intact + 1 * U),
        per_cycle=[spend(1, intact), form(1, truncated), form(1, arg)],
        publish_extent=True,
    )
    bind = cycle(
        rate=capture * intact * free,
        per_cycle=[spend(1, intact), move(1, free, bound)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "surface_gpi_cpm", U)
ligand = cell.stock(cytosol, "surface_bradykinin", U)
product = cell.stock(cytosol, "surface_des_arg9_bradykinin", U)
free = cell.stock(cytosol, "free_bdkrb2", U)
parts: tuple[Component, ...] = (
    KininPartition(active=active, intact=ligand, truncated=product, arg=bath, free=free, bound=occupied),
    Access(pool=ligand).named("bradykinin_access"),
    synthesis(active, 0.1 * U / T, source="Assume balanced delivery of mature surface CPM."),
    degradation(active, 0.1 / T, source="Illustrative surface lifetime 10 T."),
)
# Optional ligand pulse, with one illustrative free receptor unit.
start: dict[Stock, Quantity] = {active: 1 * U, ligand: 0 * U, product: 0 * U, free: 1 * U}
