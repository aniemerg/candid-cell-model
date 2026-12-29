"""A nucleotide cycle precedes docking in a dense-core pulse.

Compare CADPS2 priming at fixed mobile vesicles, GTP and Rab3A-GDP with
different assembled GAP. Count recruited with mobile and docked vesicles
and also with GDP-Rab3A. The GTP locked into that intermediate yields one
phosphate on reset. No Rab18 exchange inferred from the GAP assay.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_cadps2 import docked
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DenseCoreDocking(Component):
    source = (
        "Q15042 PMID 10859313 biochemical Rab3-GAP assay Km 75 micromolar "
        "for GTP-loaded Rab3A, kcat 1/s. Assume a local reference volume "
        "with 1 U recruited equivalent to 75 micromolar. Uncalibrated T, "
        "use 1/T matching priming instead of converting seconds. PMID "
        "17637832 mammalian chromaffin cells require Rab3a cycling and "
        "Munc18-1 for enhanced docking. Assume permissive Munc18-1 and "
        "one productive cycle per vesicle, GDP displacement by Rab3GEP "
        "during recruitment and docking on reset. Water buffered."
    )
    mobile: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    gef: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    activation = parameter(1 / (U * U * U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    load = cycle(rate=activation * gef * inactive * donor * mobile,
                 per_cycle=[move(1, mobile, recruited), spend(1, inactive), move(1, donor, displaced)])
    hydrolyze = cycle(rate=turnover * gap * recruited / (half + recruited),
                      per_cycle=[move(1, recruited, target), form(1, inactive), form(1, pi)],
                      publish_extent=True)


mobile, inactive, recruited, gef, gap = (
    cell.stock(cytosol, name, U) for name in
    ("mobile_dense_core_vesicles", "rab3a_gdp", "dense_core_rab3a_gtp",
     "active_rab3gep", "active_rab3gap1_rab3gap2")
)
route = DenseCoreDocking(mobile=mobile, inactive=inactive, donor=gtp, displaced=gdp,
                         gef=gef, gap=gap, recruited=recruited, pi=phosphate_c, target=docked)
parts: tuple[Component, ...] = (
    route,
    *(part for protein in (gef, gap) for part in (
        synthesis(protein, 0.1 * U / T, source="Assume steady delivery at unit capacity."),
        degradation(protein, 0.1 / T, source="Borrow 10 T Rab regulator lifetime from MCC."),
    )),
)
start: dict[Stock, Quantity] = {mobile: 0 * U, inactive: 0 * U, recruited: 0 * U, gef: 1 * U, gap: 1 * U}
