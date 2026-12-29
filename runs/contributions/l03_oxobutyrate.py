"""Human-GEM MAR20178 P11182. Use the shared BCKDH cohort
for a 2-oxobutyrate branch (PMID 3718468). doi:10.1111/apha.14016
summarizes isolated mitochondrial pyruvate exchange with this C4
acid. Assume reversible 1:1 exchange via the same human MPC pool.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_bckdha import active, spent, coa, co2
from runs.contributions.l03_matrix_kic import MatrixLeucineOxidation
from runs.contributions.l03_pdk4 import mpc, ims_pyruvate as pyruvate, substrate
from runs.contributions.l06_cth import ketoacid
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_propionyl import propionyl
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class C4Exchange(Component):
    source = (
        "Assume dilute antiport at 1/T per unit carrier and counterion "
        "with equal effective volumes. Exchanging two monocarboxylates "
        "cancels the proton cost of opposing passages."
    )
    carrier: Stock = reads_amount(U)
    outer: Stock = reads_amount(U)
    inner: Stock = reads_amount(U)
    pyr_c: Stock = reads_amount(U)
    pyr_m: Stock = reads_amount(U)
    k = parameter(1 / (U * U * T), nonnegative=True)
    entry = cycle(rate=k * carrier * outer * pyr_m,
                  per_cycle=[move(1, outer, inner), move(1, pyr_m, pyr_c)], publish_extent=True)
    exit_c4 = cycle(rate=k * carrier * inner * pyr_c,
                    per_cycle=[move(1, inner, outer), move(1, pyr_c, pyr_m)], publish_extent=True)


class C4Decarboxylation(MatrixLeucineOxidation):
    source = (
        "Borrow KIC half-T waits at unit inputs, without assuming "
        "preferential C4 utilization over branched substrates."
    )


keto = cell.stock(matrix, "oxobutanoate", U)
adduct = cell.stock(matrix, "bckdh_1_hydroxypropyl_thdp", U)
arm = cell.stock(matrix, "bckdh_propionyl_dihydrolipoyl", U)
parts: tuple[Component, ...] = (
    C4Exchange(carrier=mpc, outer=ketoacid, inner=keto, pyr_c=pyruvate, pyr_m=substrate),
    Access(pool=keto).named("matrix_oxobutanoate_access"),
    C4Decarboxylation(active=active, product=propionyl, keto=keto,
                      coa=coa, gas=co2, arm=arm, adduct=adduct, dithiol=spent),
)
# CTH and SDS supply C4. Each completed BCKDH passage supplies one
# C3 for PCC, one CO2 and a reduced DBT arm for DLD or reacylation.
start: dict[Stock, Quantity] = {keto: 0 * U, adduct: 0 * U, arm: 0 * U}
