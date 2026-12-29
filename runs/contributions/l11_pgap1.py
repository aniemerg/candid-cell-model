"""Resolve inositol deacylation for a fraction of attached GPI proteins.

Compare palmitate recovery and p24-limited export with equal PIGK
arrival. The original AnchorProcessing.trim branch still represents
permissive background processing with untracked fatty acid release.
Each linked molecule leaves by one route only. Count the new intermediate
in the protein and anchor balances and add both PGAP5 extents.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l02_pigk import linked, pgap5, ready, removed
from runs.contributions.l05_pnpla2 import palmitate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class InositolDeacylation(Component):
    source = (
        "Q75T13 RHEA:83663 PMID 38167496. Assume the palmitoylated "
        "inositol cohort from PIGW. Track hydrolysis before PGAP5 "
        "removal of ethanolamine phosphate (PMID 19837036). This "
        "palmitate is distinct from sn-2 oleate released by PGAP3. "
        "Borrow PGAP5 unit turnover at unit enzyme, dilute substrates "
        "and 2/T total access. Water and H+ buffered."
    )
    enzyme: Stock = reads_amount(U)
    attached: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    trimmer: Stock = reads_amount(U)
    finished: Stock = reads_amount(U)
    etnp: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    trimming = parameter(1 / (U * T), nonnegative=True)
    access = share(attached, capacity=limit * attached, grant=proportional)
    remove = cycle(rate=cleavage * enzyme * attached,
                   per_cycle=[move(1, attached, intermediate), form(1, acid)], publish_extent=True)
    trim = cycle(rate=trimming * trimmer * intermediate,
                 per_cycle=[move(1, intermediate, finished), form(1, etnp)], publish_extent=True)


active = cell.stock(cytosol, "er_active_pgap1", U)
intermediate = cell.stock(cytosol, "gpi_er_linked_deacylinositol_h8", U)
parts: tuple[Component, ...] = (
    InositolDeacylation(enzyme=active, attached=linked, intermediate=intermediate,
                        acid=palmitate, trimmer=pgap5, finished=ready, etnp=removed),
    synthesis(active, 0 * U / T, source="Optional explicit PGAP1 cohort."),
    degradation(active, 0.1 / T, source="Borrow PGAP5 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, intermediate: 0 * U}
