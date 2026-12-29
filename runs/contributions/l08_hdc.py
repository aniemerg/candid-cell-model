"""Short coexpression scenario with cytosolic HDC and HNMT.

P19113 row 193542, PMID 22767596, RHEA:20840. Count PLP-loaded
decarboxylase, retaining the cofactor. Human HNMT structures and
kinetics (PMID 11566133) support the second reaction, UniProt P50135.
Compare equal histidine pulses with and without HDC supply and initial
enzyme. Follow KMT2A methyl transfers via rapidly exchanged SAM and SAH
as in the shared polyamine scenario. Ignore histamine export and storage.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l03_bbox1 import gas
from runs.contributions.l07_kmt2a import sah, sam
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HistamineTurnover(Component):
    source = (
        "Buffered protons. Borrow the polyamine time scale of 1 T "
        "per step at unit enzyme and initial 4 U SAM. Assume unsaturated "
        "histidine and histamine, neglecting SAH inhibition."
    )
    hdc: Stock = reads_amount(U)
    hnmt: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    amine: Stock = reads_amount(U)
    methylated: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    decarboxylation = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(0.25 / (U * U * T), nonnegative=True)
    release = cycle(
        rate=decarboxylation * hdc * amino,
        per_cycle=[move(1, amino, amine), form(1, gas)], publish_extent=True,
    )
    methylate = cycle(
        rate=transfer * hnmt * amine * donor,
        per_cycle=[move(1, amine, methylated), move(1, donor, spent)], publish_extent=True,
    )


hdc = cell.stock(cytosol, "active_hdc", U)
hnmt = cell.stock(cytosol, "active_hnmt", U)
histidine = cell.stock(cytosol, "l_histidine", U)
histamine = cell.stock(cytosol, "histamine", U)
product = cell.stock(cytosol, "tele_methylhistamine", U)
path = HistamineTurnover(hdc=hdc, hnmt=hnmt, amino=histidine, amine=histamine,
                         methylated=product, gas=gas, donor=sam, spent=sah)
parts: tuple[Component, ...] = (
    path,
    *(synthesis(e, 0.05 * U / T, source="Assume balanced mature supply at 1 U.")
      for e in (hdc, hnmt)),
    *(degradation(e, 0.05 / T, source="Illustrative 20 T lifetime.") for e in (hdc, hnmt)),
)
# Add histidine explicitly. The sum of the last three stocks tracks the
# pulse, with one CO2 per conversion and one SAH per methylated product.
start: dict[Stock, Quantity] = {
    hdc: 1 * U, hnmt: 1 * U, histidine: 0 * U, histamine: 0 * U, product: 0 * U,
}
