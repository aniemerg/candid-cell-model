"""Optional luminal pulse. At fixed Phe-bearing input, add Trp-bearing
cargo and follow LAT3, LAT2 and PEPT1 fluxes. Each completed cleavage
adds a single shared neutral tripeptide and one free aromatic residue.
Treat external amino acid stocks as one bath, without epithelial polarity.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_phe_delivery import outside as phenylalanine
from runs.contributions.l08_lat2_gly import trp_o
from runs.contributions.l11_pept1 import outside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AromaticDigestion(Component):
    source = (
        "P48052 PMID 2920728, active pancreatic CPA2. PMID 20385563 "
        "comparative synthetic substrate Km at 25 C, 36.4 uM for "
        "furylacryloyl Phe-Phe and 16.3 uM for the Trp-ending analog. "
        "Assume only the relative midpoint transfers to two selected "
        "dietary tetrapeptides. One accessible tail per cargo, buffered "
        "water, matched CPO turnover, no further CPA2 cleavage."
    )
    enzyme: Stock = reads_amount(U)
    phe_cargo: Stock = reads_amount(U)
    trp_cargo: Stock = reads_amount(U)
    peptide: Stock = reads_amount(U)
    phe: Stock = reads_amount(U)
    trp: Stock = reads_amount(U)
    turnover = parameter(2 / T, nonnegative=True)
    phe_half = parameter(1 * U, within=(0.001, 1000))
    trp_half = parameter((16.3 / 36.4) * U, within=(0.001, 1000))
    _p = phe_cargo / phe_half
    _w = trp_cargo / trp_half
    _capacity = turnover * enzyme / (1 + _p + _w)
    release_phe = cycle(rate=_capacity * _p,
                        per_cycle=[move(1, phe_cargo, peptide), form(1, phe)], publish_extent=True)
    release_trp = cycle(rate=_capacity * _w,
                        per_cycle=[move(1, trp_cargo, peptide), form(1, trp)], publish_extent=True)


active, phe_food, trp_food = (
    cell.stock(cytosol, name, U) for name in (
        "luminal_active_cpa2", "luminal_phe_terminated_tetrapeptide", "luminal_trp_terminated_tetrapeptide",
    )
)
parts: tuple[Component, ...] = (
    AromaticDigestion(enzyme=active, phe_cargo=phe_food, trp_cargo=trp_food,
                      peptide=outside, phe=phenylalanine, trp=trp_o),
    synthesis(active, 0 * U / T, source="Optional incoming activated secreted CPA2."),
    degradation(active, 0.05 / T, source="Assume CPO lifetime for comparison."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, phe_food, trp_food)}
