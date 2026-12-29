"""Shared interfaces for the SC03 teaching scenarios. All new products start absent.

P60709 (ACTB) and P05091 (ALDH2) identify two human genes. These are amounts
of generic transcript and protein equivalents, not isoform-specific counts.
Zero is an explicit starting condition for the two tracked cohorts.
"""

from cellmodel import Quantity, Stock, U
from runs.nuclear_inventory import cell

cytosol = cell.subject("cytosol", "compartment")
matrix = cell.subject("mitochondrial_matrix", "compartment")

actb_mrna = cell.stock(cytosol, "actb_mrna", U)
aldh2_mrna = cell.stock(cytosol, "aldh2_mrna", U)
actb_protein = cell.stock(cytosol, "actb_monomer", U)
aldh2_precursor = cell.stock(cytosol, "aldh2_precursor", U)
start: dict[Stock, Quantity] = {
    actb_mrna: 0 * U, aldh2_mrna: 0 * U, actb_protein: 0 * U, aldh2_precursor: 0 * U,
}
