"""GP-P12694-0009083. BCKDH also oxidizes pyruvate and 2-oxoglutarate.

PMID 3593587 (Ono 1987, branched-chain alpha-keto acid dehydrogenase
purified from human liver, abstract read) measured the complex on all
three branched-chain keto acids, apparent Km 14 to 17 micromolar, and
reports that it "also oxidized pyruvate and alpha-ketoglutarate to a
lesser extent", with Km 0.98 and 2.9 mM and Vmax 0.43 and 0.08 against
0.86 micromole NADH/min/mg for 3-methyl-2-oxobutanoate. NAD and CoASH
were required.

The valine (l03_bckdha), leucine (l03_matrix_kic), isoleucine
(l03_ile_dbt) and 2-oxobutanoate (l03_bckdh_c4) substrates of this
complex are already in the cell. These two were missing, and they are
the substrates that connect it to central carbon metabolism.

Here resting BCKDH units take matrix pyruvate, releasing CO2, loading
the DBT arm and handing acetyl-CoA to the pool that citrate synthase
and the other acetyl consumers use. A second limb does the same with
2-oxoglutarate and gives succinyl-CoA. Both limbs leave a reduced DBT
arm, which DLD reoxidizes in l03_bckdha with the DLD that l03_dld
distributes, so these substrates compete with the branched-chain
pathway for sites, for free CoA and for reduced arms.

Another component sees matrix pyruvate drawn by a second consumer
beside PDC, AGXT2 and the MPC exchanges, and acetyl-CoA and succinyl-CoA
arrive without PDH or OGDH. Because both affinities are poor and the
cell holds about 1 U pools, the limbs stay small unless BCKDH is raised
or PDH is held off, which is the comparison to run.

Carbon is conserved: each capture removes one keto acid and forms one
CO2, and each transfer moves the remaining acyl group onto one CoA.
Reverse flux, substrate competition between the limbs at one site and
regulation by BCKDK are not represented. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_bckdha import active, co2, coa, spent
from runs.contributions.l03_matrix_kic import MatrixLeucineOxidation
from runs.contributions.l03_pdk4 import acetyl_coa, substrate as pyruvate
from runs.contributions.l10_idh3 import alpha_ketoglutarate
from runs.contributions.l10_propionyl import succinyl
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class SideActivity(MatrixLeucineOxidation):
    source = (
        "Measured ratio, PMID 3593587. In the dilute limit the law here "
        "is first order in substrate, so the entry coefficient scales "
        "with Vmax over Km. Pyruvate gives (0.43/0.98 mM) against "
        "(0.86/0.015 mM) for the branched reference, 0.77 percent of "
        "the 2/(U T) entry rate of l03_bckdha, so 0.0153/(U T). "
        "2-oxoglutarate gives (0.08/2.9 mM), 0.048 percent, so "
        "0.00096/(U T). The 15 micromolar midpoint of the stated 14 to "
        "17 range is assumed. Acylation and CoA transfer keep the "
        "half-T waits of the branched route, which the abstract does "
        "not resolve; only the entry step carries the measured ratio. "
        "Sites and reduced arms are returned to the shared pools."
    )


first = cell.stock(matrix, "bckdh_1_hydroxyethyl_thdp", U)
acetyl_arm = cell.stock(matrix, "bckdh_acetyl_dihydrolipoyl", U)
second = cell.stock(matrix, "bckdh_1_hydroxy_3_carboxypropyl_thdp", U)
succinyl_arm = cell.stock(matrix, "bckdh_succinyl_dihydrolipoyl", U)
parts: tuple[Component, ...] = (
    SideActivity(active=active, keto=pyruvate, gas=co2, adduct=first, arm=acetyl_arm,
                 coa=coa, dithiol=spent, product=acetyl_coa,
                 e1=0.0153 / (U * T)).named("l03b_bckdh_pyruvate_oxidation"),
    SideActivity(active=active, keto=alpha_ketoglutarate, gas=co2, adduct=second,
                 arm=succinyl_arm, coa=coa, dithiol=spent, product=succinyl,
                 e1=0.00096 / (U * T)).named("l03b_bckdh_oxoglutarate_oxidation"),
)
# Pyruvate, 2-oxoglutarate, CoA and the reduced arms keep their owners'
# policies in l03_agxt2, l10_idh3, l03_pdk4 and l03_bckdha. Illustrative:
# raise active BCKDH or lower PDH and compare acetyl-CoA, citrate and
# valine oxidation.
start: dict[Stock, Quantity] = {
    first: 0 * U, acetyl_arm: 0 * U, second: 0 * U, succinyl_arm: 0 * U,
}
