"""Matrix OGDH complex links IDH3 output to succinyl-CoA use.

PMID 9655939, human OGDH reductive succinylation. P36957 RHEA:15213
in the CoA-acylating direction. Reuse l03_dhtkd1's three-step chemistry
and assumed rates with a distinct OGDH-associated DLST and DLD cohort.
The four-carbon intermediate here is succinyl, not glutaryl. Assume
forward transfer at low succinyl-CoA, buffered protons, bound ThDP and
FAD. No independent NADH yield until the arm returns to disulfide.

Count oxidized, succinylated and reduced arms together, adjusting for
replacement of idle arms. At zero initial acylation CO2 production
equals succinyl-CoA release plus remaining succinylated arms.

R-HSA-9854473 lists Ca2+ with DLD, DLST, KGD4 and OGDH. McCormack
and Denton, Biochem J 180:533 (1979), pig heart complex at pH 7:
Ca2+ lowers the apparent Km for 2-oxoglutarate about 13-fold, from
2.1 to 0.16 mM, half-maximally near 1 micromolar. Borrowed for the
human complex. The E1 capture step now reads matrix calcium from
l03_uniporter, so MCU uptake raises 2-oxoglutarate use, succinyl-CoA
and NADH here. At zero matrix calcium the rate is as before.
E3 comes through the KGD4 adaptor in l03_kgd4.

R-HSA-69995 lipo-DLST trimer. The E2o core is a cube of eight
trimers and each succinyltransferase site lies between neighbouring
chains of one trimer, as in other 2-oxo acid dehydrogenase E2 cores
(Reactome cites PMIDs 2188967 and 9727038). A lone lipoylated chain
has an arm but no transferase site. New arms therefore reach the
OGDH cohort three at a time from one pool of free lipoylated chains.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_dhtkd1 import ArmCycle, OxoadipateCycle
from runs.contributions.l03_uniporter import matrix_calcium
from runs.contributions.l03_oxidation import nad, nadh
from runs.contributions.l03_pdk4 import coa
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_idh3 import alpha_ketoglutarate, co2
from runs.contributions.l10_propionyl import succinyl
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


e1, oxidized, acylated, reduced, e3 = (
    cell.stock(matrix, name, U) for name in (
        "thdp_ogdh", "ogdh_dlst_disulfide", "ogdh_dlst_succinyl", "ogdh_dlst_dithiol", "ogdh_dld",
    )
)


class CalciumSensitiveCycle(OxoadipateCycle):
    source = (
        "Dilute 2-oxoglutarate, so capture scales as 1/Km. Gain 12 gives "
        "the borrowed 13-fold span between no and saturating calcium. "
        "Assumed 1 U midpoint with matrix MCU output as the proxy for "
        "free calcium, as in l03_pdpr. Calcium is read and not held. "
        "ADP and pH effects on the same Km are not modeled."
    )
    calcium: Stock = reads_amount(U)
    # Redeclared under the same name so the rate below uses this
    # class's own parameter. Same value as the l03_dhtkd1 capture.
    capture = parameter(1 / (U * U * T), nonnegative=True)
    gain = parameter(12, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    decarboxylate = cycle(
        rate=capture * OxoadipateCycle.e1 * OxoadipateCycle.substrate
             * ArmCycle.oxidized * (1 + gain * calcium / (half + calcium)),
        per_cycle=[spend(1, OxoadipateCycle.substrate), spend(1, ArmCycle.oxidized),
                   form(1, OxoadipateCycle.gas), form(1, ArmCycle.acylated)],
        publish_extent=True,
    )


class CoreTrimerAssembly(Component):
    source = (
        "Three lipoylated DLST chains per trimer, three arms per extent. "
        "Collapse the two encounters into one step second order in free "
        "chains. Assume 1/(U T) joining and no release of chains from "
        "the core; neither is measured. Trimer packing into the 24-mer "
        "is taken as fast and is not resolved."
    )
    chain: Stock = reads_amount(U)
    arm: Stock = reads_amount(U)
    joining = parameter(1 / (U * T), nonnegative=True)
    join = cycle(
        rate=joining * chain * chain,
        per_cycle=[spend(3, chain), form(3, arm)], publish_extent=True,
    )


chains = cell.stock(matrix, "free_lipoyl_dlst", U)
# Measured: non-dividing primary human hepatocyte DLST half-lives 181.889
# and 184.102 h (Mathieson et al., PMID 29449567, row 1259, gene-level).
# Mean on this file's 10 min per T clock. It does not separate free
# chains from core arms, so both use it.
dlst_loss = 0.693147 / (182.9955 * 6 * T)
# OGDH half-lives 73.339 and 74.469 h, same source, row 3184.
ogdh_loss = 0.693147 / (73.904 * 6 * T)
route = CalciumSensitiveCycle(
    calcium=matrix_calcium, e1=e1, e3=e3, substrate=alpha_ketoglutarate, gas=co2,
    oxidized=oxidized, acylated=acylated, reduced=reduced,
    free=coa, product=succinyl, acceptor=nad, donor=nadh,
).named("ogdh_succinyl_transfer")
parts: tuple[Component, ...] = (
    route,
    Access(pool=oxidized).named("ogdh_dlst_idle_access"),
    # DLD has one supply and one loss, in l03_dld. l03_kgd4 docks free
    # DLD onto this cohort through the KGD4 adaptor and returns it.
    synthesis(e1, ogdh_loss * (1 * U), source="Balance 1 U of imported ThDP-loaded E1 at the measured loss."),
    degradation(e1, ogdh_loss, source="Measured hepatocyte half-life, PMID 29449567 row 3184."),
    CoreTrimerAssembly(chain=chains, arm=oxidized).named("l03_dlst_core_trimer_assembly"),
    Access(pool=chains).named("free_lipoyl_dlst_access"),
    synthesis(
        chains, dlst_loss * (1.0145 * U),
        source=(
            "Effective matrix import and lipoylation of new DLST chains. "
            "Balances 1 U of idle core arms plus the 0.0145 U free pool "
            "at the measured loss."
        ),
    ),
    degradation(chains, dlst_loss, source="Measured hepatocyte half-life, PMID 29449567 row 1259."),
    degradation(
        oxidized, dlst_loss,
        source="Measured hepatocyte half-life, PMID 29449567 row 1259. Protect engaged DLST arms.",
    ),
)
# Free chains rest where joining 3 * 0.0145**2 equals arm loss 0.000631 U/T.
start: dict[Stock, Quantity] = {
    e1: 1 * U, oxidized: 1 * U, acylated: 0 * U, reduced: 0 * U, e3: 1 * U,
    chains: 0.0145 * U,
}
