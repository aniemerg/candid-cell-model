"""Human-GEM MAR03765 and MAR06421, PMC5961061. Matrix
ketoisocaproate comes from BCAT2. Keep the separate uptake
route for cytosolic BCAT1 product in l05_dbt at net resolution.
Use the same BCKDH pool and BCKDK regulation for either source.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l05_dbt as dbt
from runs.contributions.l03_bcat2 import kic
from runs.contributions.l03_bckdha import spent
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class MatrixLeucineOxidation(Component):
    source = (
        "P12694:P21953 E1 with ThDP and P11182 E2. As for "
        "valine assume half T waits at unit inputs for each of "
        "decarboxylation, reductive acylation and CoA transfer. "
        "The fourth half T is shared DLD recycling in l03_bckdha. "
        "PMID 3593587 gives KIC 0.61 against KIV 0.86 at equal Km on "
        "purified human liver BCKDH, so scale the E1 capture by 0.709. "
        "See l03_bckdha for the measurement and its scale."
    )
    active: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    adduct: Stock = reads_amount(U)
    arm: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    dithiol: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    e1 = parameter(0.709 * 2 / (U * T), nonnegative=True)
    load = parameter(2 / T, nonnegative=True)
    e2 = parameter(2 / (U * T), nonnegative=True)
    capture = cycle(rate=e1 * active * keto,
                    per_cycle=[move(1, active, adduct), spend(1, keto), form(1, gas)],
                    publish_extent=True)
    acylate = cycle(rate=load * adduct,
                    per_cycle=[move(1, adduct, arm)], publish_extent=True)
    transfer = cycle(rate=e2 * arm * coa,
                     per_cycle=[move(1, arm, dithiol), move(1, coa, product)],
                     publish_extent=True)


adduct = cell.stock(matrix, "bckdh_1_hydroxy_3_methylbutyl_thdp", U)
arm = cell.stock(matrix, "bckdh_isovaleryl_dihydrolipoyl", U)
# When CoA is scarce isovaleryl arms withhold sites from valine.
# Local CO2 extent equals C5 on E1 and DBT plus delivery to IVD/GLYAT.
parts: tuple[Component, ...] = (
    MatrixLeucineOxidation(active=dbt.active, product=dbt.product, keto=kic,
                           coa=dbt.coa, gas=dbt.co2, arm=arm, adduct=adduct, dithiol=spent),
)
start: dict[Stock, Quantity] = {adduct: 0 * U, arm: 0 * U}
