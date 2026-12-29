"""MAR01710 SCPx cleavage is in l08_dhca. Supply its precursor
from the non-12-hydroxylated AKR1C4 branch. Compare BAAT access
to chenodeoxycholoyl-CoA as CYP8B1 varies. Retain C27 through three
oxidations using three matrix NADPH and O2, then C24 and C3 on
peroxisomal cleavage. Do not debit a second cleavage or ligation.
"""
from cellmodel import Component, Quantity, Stock, U, cycle, move, reads_amount, spend
from runs.contributions import l06_cyp27a1 as cyp
from runs.contributions.l08_dhca import acid
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class DiolOxidation(Component):
    source = (
        "Q02318 PMID 12077124 classical hepatic bile acid synthesis. "
        "Borrow l06_cyp27a1 rapid sterol exchange and FDX1 relay. "
        "Use only residual capacity after the THCA branch, 1 U "
        "midpoints and shared 1/T maximum. Preferential access of "
        "triol is assumed. Buffer H+ and water."
    )
    enzyme: Stock = reads_amount(U)
    reductase: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    triol: Stock = reads_amount(U)
    other_alcohol: Stock = reads_amount(U)
    other_aldehyde: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    _free = enzyme * (1*U) / (1*U + triol + other_alcohol + other_aldehyde)
    _relay = reductase / (1*U + reductase) * carrier / (1*U + carrier)
    _redox = donor / (1*U + donor) * gas / (1*U + gas)
    _rate = cyp.parts[0].turnover * _free * _relay * _redox / (1*U + substrate + alcohol + aldehyde)
    first = cycle(rate=_rate * substrate,
                  per_cycle=[move(1, substrate, alcohol), move(1, donor, spent), spend(1, gas)])
    second = cycle(rate=_rate * alcohol,
                   per_cycle=[move(1, alcohol, aldehyde), move(1, donor, spent), spend(1, gas)])
    finish = cycle(rate=_rate * aldehyde,
                   per_cycle=[move(1, aldehyde, product), move(1, donor, spent), spend(1, gas)],
                   publish_extent=True)


# l03_diol_entry delivers the cytosolic diol of l06_akr1d1 here, as
# l03_triol_entry and l06_terminal_sterol do for the other sterols. The
# side-chain oxidation below reads this matrix pool.
bile_diol = cell.stock(matrix, "matrix_5beta_cholestane_3alpha_7alpha_diol", U)
alcohol = cell.stock(matrix, "dhca_25r_alcohol", U)
aldehyde = cell.stock(matrix, "dhca_25r_aldehyde", U)
parts: tuple[Component, ...] = (
    DiolOxidation(enzyme=cyp.active, reductase=cyp.fdxr, carrier=cyp.fdx1, triol=cyp.triol,
                  other_alcohol=cyp.alcohol, other_aldehyde=cyp.aldehyde, substrate=bile_diol,
                  alcohol=alcohol, aldehyde=aldehyde, product=acid,
                  gas=cyp.oxygen, donor=cyp.nadph, spent=cyp.nadp),
)
start: dict[Stock, Quantity] = {alcohol: 0 * U, aldehyde: 0 * U, bile_diol: 0 * U}
