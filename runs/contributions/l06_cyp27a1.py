"""Supply the SLC27A5 substrate in Human-GEM 2.2.0 MAR01627
(CC BY 4.0) without duplicating ER-face ligation in l06_thca_entry.
Compare choloyl production as mitochondrial FDX1 varies. One C27
sterol throughout, three oxygen and three NADPH per THCA supplied.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l03_star import fdxr, fdx1, nadph, nadp, oxygen
from runs.contributions.l06_thca_entry import acid
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class SideChainOxidation(Component):
    source = (
        "Q02318 mitochondrial CYP27A1 three-step 25R side-chain "
        "oxidation, PMID 12077124, Reactome THCA pathway. Assume "
        "free acid "
        "return to the ER face. Borrow l03_star rapid FDX1 shuttling, "
        "1 U redox midpoints and 1/T site turnover shared over "
        "three stages. Buffer water and protons."
    )
    enzyme: Stock = reads_amount(U)
    reductase: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _relay = reductase / (1 * U + reductase) * carrier / (1 * U + carrier)
    _redox = donor / (1 * U + donor) * gas / (1 * U + gas)
    _scale = turnover * enzyme * _relay * _redox / (1 * U + substrate + alcohol + aldehyde)
    first = cycle(rate=_scale * substrate,
                  per_cycle=[move(1, substrate, alcohol), move(1, donor, spent), spend(1, gas)])
    second = cycle(rate=_scale * alcohol,
                   per_cycle=[move(1, alcohol, aldehyde), move(1, donor, spent), spend(1, gas)])
    finish = cycle(rate=_scale * aldehyde,
                   per_cycle=[move(1, aldehyde, product), move(1, donor, spent), spend(1, gas)],
                   publish_extent=True)


active = cell.stock(matrix, "active_cyp27a1", U)
# l03_triol_entry delivers the cytosolic triol of l06_akr1d1 here, as
# l06_terminal_sterol does for the 27-hydroxylated forms. The enzyme
# reads this matrix pool, not the cytosolic one.
triol = cell.stock(matrix, "matrix_5beta_cholestane_3alpha_7alpha_12alpha_triol", U)
alcohol = cell.stock(matrix, "thca_25r_alcohol", U)
aldehyde = cell.stock(matrix, "thca_25r_aldehyde", U)
parts: tuple[Component, ...] = (
    SideChainOxidation(enzyme=active, reductase=fdxr, carrier=fdx1, substrate=triol,
                       alcohol=alcohol, aldehyde=aldehyde, product=acid,
                       gas=oxygen, donor=nadph, spent=nadp),
    synthesis(active, 0.05 * U / T, source="Assume imported enzyme balanced at 1 U."),
    degradation(active, 0.05 / T, source="Borrow FDX1 residence of 20 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, alcohol: 0 * U, aldehyde: 0 * U, triol: 0 * U}
