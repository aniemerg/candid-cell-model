"""P24752 RHEA:21036, thiolytic direction of mitochondrial ACAT1.

PMID 17371050, human T2. At 25 degrees C the reported apparent Km for
acetoacetyl-CoA is 4 micromolar with 40 mM KCl and 8 micromolar with
40 mM NaCl. Compare alternative buffered assay contexts by borrowing
the twofold ratio only. Neither concentration is a matrix estimate.
Assume a ketone-use pulse with downstream citrate demand, with separate
condensation. An optional OXCT2 source retains its own tissue gate.

R-HSA-70839 ACAT1 tetramer. Human T2 is a homotetramer, a pair of
tight thiolase dimers (crystal structure, PMID 17371050). Build
active_acat1_tetramer from four chains of one free matrix pool. The
tracked matrix potassium of l10_mitok counts only what entered through
the channel and starts at zero, above an unresolved resting level far
beyond the 40 mM assay, so the K+ site is taken as occupied and
salt_factor stays at 1 here.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_pdk4 import acetyl_coa, coa
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_oxct2 import acetoacetyl
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AcetoacetylThiolysis(Component):
    source = (
        "Assume independent substrate saturation, each midpoint 1 U "
        "for the KCl reference. Set salt_factor to 2 for the NaCl "
        "affinity comparison with fixed turnover. Use 1/T maximal "
        "turnover per active tetramer, giving 0.5 U/T acetyl-CoA at "
        "unit inputs for the reference, on the citrate supply scale."
    )
    tetramer: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    branched: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    salt_factor = parameter(1.0, within=(1, 2))
    turnover = parameter(1 / T, nonnegative=True)
    cleavage = cycle(
        rate=turnover * tetramer * keto / (salt_factor * (1 * U) + keto + branched) * free / (1 * U + free),
        per_cycle=[spend(1, keto), spend(1, free), form(2, acetyl)], publish_extent=True,
    )


class TetramerAssembly(Component):
    source = (
        "PMID 17371050 homotetramer. Collapse dimer formation and "
        "dimer pairing into one step second order in free chains. "
        "Assume 1/(U T) joining and no dissociation; neither is "
        "measured. The thiolysis turnover per tetramer is unchanged."
    )
    chain: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    joining = parameter(1 / (U * T), nonnegative=True)
    join = cycle(
        rate=joining * chain * chain,
        per_cycle=[spend(4, chain), form(1, assembled)], publish_extent=True,
    )


active = cell.stock(matrix, "active_acat1_tetramer", U)
chain = cell.stock(matrix, "free_acat1_chain", U)
# Measured: non-dividing primary human hepatocyte ACAT1 half-lives 319.763
# and 344.868 h (Mathieson et al., PMID 29449567, row 51, gene-level). Mean
# on this file's 10 min per T clock. It does not separate free chains from
# tetramers, so both use it.
loss = 0.693147 / (332.3155 * 6 * T)
branched = cell.stock(matrix, "2_methylacetoacetyl_coa", U)
reaction = AcetoacetylThiolysis(tetramer=active, keto=acetoacetyl, branched=branched, free=coa, acetyl=acetyl_coa)
parts: tuple[Component, ...] = (
    reaction,
    TetramerAssembly(chain=chain, assembled=active).named("l03_acat1_tetramer_assembly"),
    Access(pool=chain).named("free_acat1_chain_access"),
    synthesis(
        chain, loss * (4.0186 * U),
        source=(
            "Effective matrix import of mature chains. Balances 1 U of "
            "tetramer, four chains per unit, plus the 0.0186 U free pool "
            "at the measured loss."
        ),
    ),
    degradation(chain, loss, source="Measured hepatocyte half-life, PMID 29449567 row 51."),
    degradation(active, loss, source="Measured hepatocyte half-life, PMID 29449567 row 51."),
)
# One substrate-bound and one free CoA become two acetyl-bound CoA.
# Free chains rest where joining 0.0186**2 equals tetramer loss 0.000348 U/T.
start: dict[Stock, Quantity] = {active: 1 * U, branched: 0 * U, chain: 0.0186 * U}
