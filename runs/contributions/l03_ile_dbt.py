"""Human-GEM MAR06419 and MAR06420, PMC5961061, P11182. Use BCAT2 O15382 to supply
(3S)-3-methyl-2-oxopentanoate from L-isoleucine and form the
(2S)-2-methylbutyryl arm in TPP-loaded BCKDH. l03_bcat2 returns
PMP to PLP with oxoglutarate. The l03_bckdha DLD cycle recovers
the same resting sites from reduced DBT after transfer.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_bcat2 import plp, pmp
from runs.contributions.l03_bckdha import active, spent, coa, co2
from runs.contributions.l03_m1g9 import amino
from runs.contributions.l11_acadsb import precursor
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class IleToBranchedEster(Component):
    source = (
        "Approximate isoleucine by the valine arm: one T for each "
        "initial PLP transfer and half T each for E1 CO2 loss, "
        "intracomplex DBT reduction with C5 transfer and DBT "
        "thiolysis at unit partners. No separate E3 or PLP pool. "
        "PMID 3593587 gives KMV 0.51 against KIV 0.86 at equal Km on "
        "purified human liver BCKDH, so scale the E1 capture by 0.593. "
        "See l03_bckdha for the measurement and its scale."
    )
    plp: Stock = reads_amount(U)
    pmp: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    unit: Stock = reads_amount(U)
    adduct: Stock = reads_amount(U)
    acyl: Stock = reads_amount(U)
    dithiol: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    e1 = parameter(0.593 * 2 / (U * T), nonnegative=True)
    load = parameter(2 / T, nonnegative=True)
    e2 = parameter(2 / (U * T), nonnegative=True)
    accept = cycle(rate=k * plp * amino,
                   per_cycle=[move(1, plp, pmp), move(1, amino, keto)], publish_extent=True)
    oxidize = cycle(rate=e1 * unit * keto,
                    per_cycle=[move(1, unit, adduct), spend(1, keto), form(1, gas)], publish_extent=True)
    load_arm = cycle(rate=load * adduct,
                     per_cycle=[move(1, adduct, acyl)], publish_extent=True)
    transfer = cycle(rate=e2 * acyl * coa,
                     per_cycle=[move(1, acyl, dithiol), move(1, coa, ester)], publish_extent=True)


adduct = cell.stock(matrix, "bckdh_hydroxymethylbutyl_thdp", U)
keto = cell.stock(matrix, "s_3_methyl_2_oxopentanoate", U)
acyl = cell.stock(matrix, "bckdh_s_2_methylbutyryl_dihydrolipoyl", U)
route = IleToBranchedEster(plp=plp, pmp=pmp, amino=amino, keto=keto, adduct=adduct, unit=active,
                          acyl=acyl, dithiol=spent, gas=co2, coa=coa, ester=precursor)
parts: tuple[Component, ...] = (route,)
# At equal Ile compare IARS2 access with and without transamination.
# Each C6 diverted reaches C5 plus CO2. C5 adduct and acyl remaining plus transfer
# extent counts CO2 made even if CoA is limiting.
start: dict[Stock, Quantity] = {adduct: 0 * U, keto: 0 * U, acyl: 0 * U}
