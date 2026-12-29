"""Optional enterocyte-like pulse of neutral dietary tripeptide.

Assume one alanine equivalent and two other residues per cargo. The shared
alanine pool is available to AARS1 and LAT2. Count unassigned residues in
a separate sink. Track proton equivalents transferred, without inferring pH.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l11_lat2 import alanine
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PeptideImport(Component):
    source = (
        "P46059 row 273364 (ISS), tripeptide import. Borrow 1 H+ per neutral "
        "cargo from oocyte neutral dipeptide measurements summarized in "
        "doi:10.1152/physiologyonline.1998.13.3.123. Restrict to inward "
        "proton drive. Assume accessible acid equivalents proxy proton "
        "availability in a finite luminal pulse. Ignore electrical work."
    )
    surface: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    buffered: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    enter = cycle(
        rate=activity * surface * outside * acid,
        per_cycle=[move(1, outside, inside), move(1, acid, buffered)], publish_extent=True,
    )


class PeptideDigestion(Component):
    source = (
        "Nutrition Research Reviews, Are intact peptides absorbed from the "
        "healthy gut in the adult human?, Fig 1. Lump cytosolic peptide "
        "hydrolysis into one effective activity, buffered water. Set mean "
        "digestion time to half the 1 T initial import time at unit inputs "
        "to represent rapid but finite intracellular processing."
    )
    enzyme: Stock = reads_amount(U)
    peptide: Stock = reads_amount(U)
    ala: Stock = reads_amount(U)
    other: Stock = reads_amount(U)
    cleavage = parameter(2 / (U * T), nonnegative=True)
    digest = cycle(
        rate=cleavage * enzyme * peptide,
        per_cycle=[spend(1, peptide), form(1, ala), form(2, other)], publish_extent=True,
    )


active = cell.stock(cytosol, "apical_slc15a1", U)
peptidase = cell.stock(cytosol, "active_dietary_peptidases", U)
outside = cell.stock(cytosol, "luminal_neutral_tripeptide", U)
inside = cell.stock(cytosol, "imported_neutral_tripeptide", U)
acid = cell.stock(cytosol, "luminal_proton_budget", U)
buffered = cell.stock(cytosol, "buffered_pept1_protons", U)
other = cell.stock(cytosol, "other_dietary_residues", U)
entry = PeptideImport(surface=active, outside=outside, inside=inside, acid=acid, buffered=buffered)
digestion = PeptideDigestion(enzyme=peptidase, peptide=inside, ala=alanine, other=other)
parts: tuple[Component, ...] = (
    entry, digestion,
    *(part for pool in (active, peptidase) for part in (
        synthesis(pool, 0.05 * U / T, source="Assume balanced maturation at one U."),
        degradation(pool, 0.05 / T, source="Assume 20 T lifetime as for SMCT1."),
    )),
)
start: dict[Stock, Quantity] = {
    active: 1 * U, peptidase: 1 * U, outside: 0 * U, inside: 0 * U,
    acid: 1 * U, buffered: 0 * U, other: 0 * U,
}
