"""Q16836 RHEA:22432. Forward HADH oxidation before thiolysis.

At pH 5 the reported acetoacetyl-CoA Km is 34.5 micromolar
(PMID 10231530). The 24.2 micromolar NADH Km (PMID 16725361) also
concerns a reverse substrate. Neither sets a forward rate. Select
dilute matrix C4 and C8 (3S) thioesters, buffer protons and water.
C8 product enters the single ACAA2 route in l09_echs1. Use its
existing C6 output and enzyme rather than supplying another copy.
C4 product enters ACAT1. Both branches also supply complex I.

R-HSA-71052 HADH dimer. PMID 10231530, human heart enzyme crystal
structure: a homodimer, each chain with an NAD site. The C4 and C8
oxidations here and the C6 step in l03_acads all read the dimer.
It was supplied whole. Now it is built from two imported chains,
so chain supply limits 3-hydroxyacyl-CoA oxidation and the NADH
it gives complex I. No monomer activity is assumed. Mathieson
PMID 29449567 Data 2 row 1942, 241.379 and 280.853 h, is not
applied. The borrowed 10 T clock is kept so the default is
unchanged. Implemented, not executed.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l03_oxidation import nad, nadh
from runs.contributions.l09_echs1 import active, shortened as hexanoyl
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_hsd17b10 import MediumChainOxidation, echs1, hydroxy, keto
from runs.contributions.l10_oxct2 import acetoacetyl
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ShortChainOxidation(MediumChainOxidation):
    source = (
        "P30084 ECHS1 hydration of crotonyl-CoA, Q16836 HADH oxidation. "
        "Borrow C8 hydration and oxidation scales of 1/T and 0.5/T at "
        "unit inputs. Retain both enzymes over each transfer."
    )


class AlternateOctanoylOxidation(Component):
    source = (
        "Assume the C4 turnover scale for the medium-chain substrate "
        "and low site occupancy. Share C8 with HSD17B10 under a 2/T "
        "ceiling, twice the joint unit-input hazard."
    )
    enzyme: Stock = reads_amount(U)
    hydroxy: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(hydroxy, capacity=ceiling * hydroxy, grant=proportional)
    oxidize = cycle(
        rate=activity * enzyme * hydroxy * oxidized,
        per_cycle=[spend(1, hydroxy), spend(1, oxidized), form(1, keto), form(1, reduced)],
        publish_extent=True,
    )


class Dimerization(Component):
    source = (
        "Assumed. Two chains per dimer, second order in free chain at "
        "1/(U T), stable once formed. No measured association rate."
    )
    chain: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    joining = parameter(1 / (U * T), nonnegative=True)
    pair = cycle(rate=joining * chain * chain,
                 per_cycle=[spend(2, chain), form(1, dimer)], publish_extent=True)


# Measured: non-dividing primary human hepatocyte HADH half-lives 241.379
# and 280.853 h (Mathieson et al., PMID 29449567, row 1942, gene-level).
# Mean on a 10 min per T clock, replacing a borrowed 10 T dimer lifetime.
loss = 0.693147 / (261.116 * 6 * T)
# Rest point, arithmetic in U and T. Dimer loss 0.000442426/T at 1 U
# needs 0.000442426 U/T of dimers, so free chain rests at its square
# root, 0.0210339 U. Supply is two per dimer plus the free loss:
# 0.00088485 + 0.00210339 = 0.00298824 U/T. Replaces the direct supply
# of dimers. Absorbs translation, import and processing.
# No Translation makes HADH.
chain = cell.stock(matrix, "free_hadh_chain", U)
hadh = cell.stock(matrix, "active_hadh_dimer", U)
crotonyl = cell.stock(matrix, "crotonyl_coa", U)
c4 = cell.stock(matrix, "hydroxybutyryl_coa_3s", U)
short = ShortChainOxidation(hydratase=echs1, enzyme=hadh, enoyl=crotonyl,
                            hydroxy=c4, keto=acetoacetyl, oxidized=nad, reduced=nadh)
medium = AlternateOctanoylOxidation(enzyme=hadh, hydroxy=hydroxy, keto=keto,
                                    oxidized=nad, reduced=nadh)
parts: tuple[Component, ...] = (
    short, medium,
    Dimerization(chain=chain, dimer=hadh).named("l03b_hadh_dimer_assembly"),
    Access(pool=chain).named("l03b_free_hadh_chain_access"),
    # HADH oxidation here and the ECHS1 dehydration of l03_echs1_reverse
    # both draw on the C4 hydroxyacyl pool.
    Access(pool=c4).named("l03b_hydroxybutyryl_coa_access"),
    synthesis(chain, 0.00298824 * U / T, source="Balance 1 U dimers and free chain loss."),
    degradation(chain, 0.1 / T, source="Assumed 10 T mean life of an unpaired chain."),
    degradation(hadh, loss, source="Measured hepatocyte half-life, PMID 29449567 row 1942."),
)
start: dict[Stock, Quantity] = {hadh: 1 * U, chain: 0.0210339 * U, crotonyl: 0 * U, c4: 0 * U}
