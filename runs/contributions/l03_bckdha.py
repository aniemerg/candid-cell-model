"""P12694 RHEA:13457. Active BCKDHA:BCKDHB E1 alpha2 beta2,
lipoylated DBT E2 and DLD E3 reside in the existing BCKDH unit.
MAR06416, PMC5961061. Follow one accessible arm per such unit. Resolve occupied states
for matrix 3-methyl-2-oxobutanoate and leave the leucine branch
in l05_dbt at its existing net resolution.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_acad8 import isobutyryl
from runs.contributions.l03_pdk4 import coa
from runs.contributions.l03_oxidation import nad, nadh
from runs.contributions.l05_dbt import active
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_idh3 import co2
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class ValineOxidation(Component):
    source = (
        "P11182 transfer and P09622 reoxidation. Assume TPP and "
        "FAD retained, buffered protons. Match DBT net 2 T cycle at "
        "unit substrates with four equal half T mean waits. Restrict "
        "BCKDK, competitor and loss access to resting complexes. "
        "E3 reoxidation is linear in docked DLD and keeps its earlier "
        "rate at 1 U docked. The catalyst is read and retained."
    )
    reductase: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    acyl: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    thioester: Stock = reads_amount(U)
    dithiol: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    acylation = parameter(2 / T, nonnegative=True)
    # Measured substrate preference, PMID 3593587 (Ono 1987, abstract read;
    # purified human liver BCKDH assayed with excess lipoamide
    # oxidoreductase): Vmax 0.86, 0.61 and 0.51 micromole NADH per min per
    # mg for KIV, KIC and KMV, with apparent Km 14 to 17 micromolar for all
    # three. Equal Km means the Vmax ratio alone carries the preference on
    # the dilute, first-order-in-keto-acid form these modules use. KIV is
    # the reference and keeps 2/(U T).
    e1 = parameter(2 / (U * T), nonnegative=True)
    e2 = parameter(2 / (U * T), nonnegative=True)
    e3 = parameter(2 / (U * U * T), nonnegative=True)
    capture = cycle(
        rate=e1 * resting * keto,
        per_cycle=[move(1, resting, intermediate), spend(1, keto), form(1, gas)], publish_extent=True,
    )
    # Same complex. DBT disulfide accepts the E1-bound C4 and
    # reducing equivalents, regenerating the unmodified ThDP site.
    load_arm = cycle(rate=acylation * intermediate,
                     per_cycle=[move(1, intermediate, acyl)], publish_extent=True)
    transfer = cycle(
        rate=e2 * acyl * free,
        per_cycle=[move(1, acyl, dithiol), move(1, free, thioester)], publish_extent=True,
    )
    # Human-GEM MAR06417, P11182. Assume a neutral transfer ratio
    # against the 2/(U T) forward rate. Reduced DBT arms from the
    # isoleucine branch can also accept isobutyryl from ACAD8 input.
    reverse = parameter(2 / (U * T), nonnegative=True)
    reload = cycle(
        rate=reverse * dithiol * thioester,
        per_cycle=[move(1, dithiol, acyl), move(1, thioester, free)], publish_extent=True,
    )
    recycle = cycle(
        rate=e3 * reductase * dithiol * oxidized,
        per_cycle=[move(1, dithiol, resting), move(1, oxidized, reduced)], publish_extent=True,
    )


adduct = cell.stock(matrix, "bckdh_hydroxyisobutyl_thdp", U)
kiv = cell.stock(matrix, "ketoisovalerate", U)
acyl = cell.stock(matrix, "bckdh_isobutyryl_dihydrolipoyl", U)
spent = cell.stock(matrix, "bckdh_dihydrolipoyl", U)
# CPX-2216 DLD on the DBT core. l03_dld docks it from the free pool.
dld = cell.stock(matrix, "bckdh_docked_dld", U)
route = ValineOxidation(reductase=dld, intermediate=adduct, resting=active, keto=kiv, gas=co2,
                        acyl=acyl, free=coa,
                        thioester=isobutyryl, dithiol=spent, oxidized=nad, reduced=nadh)
# PMID 29449567 Data 2 row 495 human hepatocyte BCKDHA
# half-lives 124.84 and 145.99 h pool states. Retain l05_dbt loss.
# At equal KIV vary CoA. CO2 made equals E1 adduct plus acyl-arm inventory plus
# net transfer (transfer less reload). NAD shortage holds dithiol.
parts: tuple[Component, ...] = (route, Access(pool=spent).named("reduced_dbt_access"))
start: dict[Stock, Quantity] = {adduct: 0 * U, kiv: 0 * U, acyl: 0 * U, spent: 0 * U, dld: 1 * U}
