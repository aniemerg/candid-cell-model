"""Human-GEM MAR03865 RHEA:70296. PMC7711302 reports approximately
50-fold higher catalytic efficiency for aspartate than cysteine sulfinate
with recombinant human GOT2 at pH 8 and 20 mM oxoglutarate. Use this
dimensionless ratio in the dilute limit with equal oxoglutarate response.
Unlike cytosolic GOT1 this route requires matrix sulfinate availability.
No transport from l02_csad assumed. Buffer protons and water.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_ethe1 import sulfite
from runs.contributions.l03_got2 import active, alpha_ketoglutarate, glutamate
from runs.contributions.l03_pdk4 import substrate as pyruvate
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class MatrixSulfinate(Component):
    source = (
        "Reuse PLP-loaded GOT2 and its supply and loss. Scale the "
        "aspartate-to-glutamate coefficient in l03_got2, assuming "
        "low combined occupancy. Give spontaneous decomposition "
        "a short illustrative 0.5 T lifetime."
    )
    enzyme: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    glutamate: Stock = reads_amount(U)
    pyruvate: Stock = reads_amount(U)
    sulfite: Stock = reads_amount(U)
    k = parameter((0.143 / 50) / (U * U * T), nonnegative=True)
    decay = parameter(2 / T, nonnegative=True)
    transfer = cycle(rate=k * enzyme * amino * acceptor,
                     per_cycle=[move(1, amino, keto), move(1, acceptor, glutamate)], publish_extent=True)
    split = cycle(rate=decay * keto,
                  per_cycle=[spend(1, keto), form(1, pyruvate), form(1, sulfite)], publish_extent=True)


amino = cell.stock(matrix, "sulfinoalanine", U)
keto = cell.stock(matrix, "sulfinylpyruvate", U)
# Decarboxylation to hypotaurine in l09_csad draws on the same sulfinoalanine
# as the transamination here, so the pool needs one shared policy.
route = MatrixSulfinate(enzyme=active, amino=amino, keto=keto, acceptor=alpha_ketoglutarate,
                        glutamate=glutamate, pyruvate=pyruvate, sulfite=sulfite)
parts: tuple[Component, ...] = (
    Access(pool=amino).named("matrix_sulfinoalanine_access"),
    route,
)
# At fixed matrix sulfinate input compare k=0 with reference. Each
# split supplies one C3 for PDC and one sulfur to the ETHE1 product pool.
start: dict[Stock, Quantity] = {amino: 0 * U, keto: 0 * U}
