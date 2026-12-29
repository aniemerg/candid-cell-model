"""Extend ALG13/14 product on the cytosolic ER face.

Count one dolichol carrier through all four glycan states. For a pulse
starting at chitobiose, M1 + 2 M2 + 3 M3 equals GDP released on this
branch. GDP-mannose access is shared with GMDS and DPM synthase.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_glycan import ready
from runs.contributions.l10_cyclase import gdp
from runs.contributions.l12_gmds import mannose
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MannoseTransfer(Component):
    source = (
        "Q9BT22 row 651222 IDA, RHEA:13865: ALG1 beta1,4 transfer. "
        "doi:10.1038/s42003-022-03066-9 reconstituted human ALG2: "
        "both alpha1,3 and alpha1,6 additions, pool alternative M2 "
        "intermediates without imposing an order. One GDP-mannose per "
        "transfer, protons buffered. Assume unsaturated acceptors and "
        "unit-input 1/T transfer as for DPM synthase in l12_gmds."
    )
    enzyme: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(
        rate=activity * enzyme * donor * acceptor,
        per_cycle=[move(1, donor, released), move(1, acceptor, product)],
        publish_extent=True,
    )


alg1 = cell.stock(cytosol, "er_active_alg1", U)
alg2 = cell.stock(cytosol, "er_active_alg2", U)
m1 = cell.stock(cytosol, "er_man1_glcnac2_pp_dol", U)
m2 = cell.stock(cytosol, "er_man2_glcnac2_pp_dol", U)
m3 = cell.stock(cytosol, "er_man3_glcnac2_pp_dol", U)
first, second, third = (
    MannoseTransfer(
        enzyme=enzyme, acceptor=before, product=after, donor=mannose, released=gdp,
    ).named(name)
    for name, enzyme, before, after in (
        ("alg1_beta14", alg1, ready, m1),
        ("alg2_first_arm", alg2, m1, m2),
        ("alg2_second_arm", alg2, m2, m3),
    )
)
parts: tuple[Component, ...] = (
    first, second, third,
    *(part for enzyme in (alg1, alg2) for part in (
        synthesis(enzyme, 0.05 * U / T, source="Assume net delivery balanced at one U."),
        degradation(enzyme, 0.05 / T, source="Borrow l12_gmds 20 T ER enzyme lifetime."),
    )),
)
start: dict[Stock, Quantity] = {alg1: 1 * U, alg2: 1 * U, m1: 0 * U, m2: 0 * U, m3: 0 * U}
