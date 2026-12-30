"""GFPT1, GFPT2 and GNPNAT1 supply GlcNAc-6-P for PGM3 and UAP1.

Q06210 RHEA:13237. Human GFAT1 assays (PMIDs 32019926, 35229715)
motivate apparent glutamine and F6P Km of 1.1 and 0.08 mM and
UDP-GlcNAc feedback. Use 1 mM/U locally as in l10_gnpda1. Transfer
one amide nitrogen. Glucosamine 6-P can return to F6P via GNPDA1 or
receive one acetyl group from acetyl-CoA (GNPNAT1 EC 2.3.1.4).
AMDHD2 can remove the acetyl group again as acetate.

O94808 GFPT2 uses the same substrates. PMID 35229715 Table 2 and
Fig 5E, recombinant human enzymes, give UDP-GlcNAc IC50 values of
57.0 and 367.3 µM for GFPT1 and GFPT2 respectively. At 1 mM/U use
0.057 and 0.3673 U in a unit-slope response, with GFPT2 glutamine
and F6P Km 0.5 and 0.29 mM. Compare at fixed total active enzyme.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_naa80 import coa, donor as acetyl
from runs.contributions.l02_glycan import donor
from runs.contributions.l05_snat1 import glutamine
from runs.contributions.l06_amdhd2 import glcn6
from runs.contributions.l08_vglut1 import glutamate
from runs.contributions.l09_hexb import phosphate
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_fbp2 import f6p
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.oligomerization import homomer
from runs.protein_turnover import degradation, synthesis


class HexosamineSupply(Component):
    source = (
        "Assume independent saturation, no uncoupled glutamine hydrolysis, "
        "and equal maximal turnover for both forms. Match GNPDA1 maximum "
        "of 1/T and assume 1 U/T acetylation at unit inputs."
    )
    amidase: Stock = reads_amount(U)
    alternative: Stock = reads_amount(U)
    transferase: Stock = reads_amount(U)
    fructose: Stock = reads_amount(U)
    gln: Stock = reads_amount(U)
    glu: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    acyl: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    feedback: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    # Conditional kinetic update. These terms supersede the dilute or
    # illustrative midpoint assumptions for the named substrates only.
    # GNPNAT1 Q96EK6, human apparent Km 26 uM for acetyl-coenzyme A, PMID 18601654.
    # Assume 100 micromolar per U for acetyl_coa. Retain the original low-substrate slope.
    apparent_gnpnat1_acyl = parameter(0.26 * U, within=(1e-8, 100000))
    aminate = cycle(
        rate=turnover * amidase * fructose / (0.08 * U + fructose)
        * gln / (1.1 * U + gln) * (0.057 * U / (0.057 * U + feedback)),
        per_cycle=[move(1, fructose, amino), move(1, gln, glu)],
        publish_extent=True,
    )
    aminate_two = cycle(
        rate=turnover * alternative * fructose / (0.29 * U + fructose)
        * gln / (0.5 * U + gln) * (0.3673 * U / (0.3673 * U + feedback)),
        per_cycle=[move(1, fructose, amino), move(1, gln, glu)],
        publish_extent=True,
    )
    acetylate = cycle(
        rate=(transfer * transferase * acyl * amino)
                 * apparent_gnpnat1_acyl / (apparent_gnpnat1_acyl + acyl),
        per_cycle=[move(1, acyl, coa), move(1, amino, product)],
        publish_extent=True,
    )


gfpt1 = cell.stock(cytosol, "active_gfpt1", U)
gfpt2 = cell.stock(cytosol, "active_gfpt2", U)
gnpnat1 = cell.stock(cytosol, "active_gnpnat1", U)
reaction = HexosamineSupply(
    alternative=gfpt2,
    amidase=gfpt1, transferase=gnpnat1, fructose=f6p, gln=glutamine, glu=glutamate,
    amino=glcn6, acyl=acetyl, coa=coa, product=phosphate, feedback=donor,
)
# Human GFPT2, UniProtKB O94808, RHEA:13237.
# PMID 33303629 reports a recombinant human GFAT2 tetramer in solution.
# Keep the original delivery route and mature start. Count one competent
# site per assembled chain. Assembly order and all rate scales are assumed.
gfpt2_assembly = homomer(
    "GFPT2", cytosol, gfpt2, ((1, 1, 2), (2, 2, 4)), particles=False,
    association=0.5 / (U * T), dissociation=0.05 / T,
    occupancy=0 / U, loss=0.025 / T,
    source="PMID 33303629 reports a recombinant human GFAT2 tetramer in solution. Precursor turnover is assumed.",
)
expression_birth = expression_sources.supply(
    "GFPT2", gfpt2_assembly.chain, 0 * U / T,
    source='Optional GFPT2 pulse for isoform comparison.',
    route="rapid", existing_message=True,
)
parts: tuple[Component, ...] = (
    reaction, Access(pool=glcn6).named("glcn6p_access"),
    *expression_birth.parts,
    degradation(gfpt2, 0.1 / T, source="Assume the same lifetime as GFPT1."),
    *(p for e in (gfpt1, gnpnat1) for p in (
        synthesis(e, 0.1 * U / T, source="Assume 1 U active supply as for PGM3."),
        degradation(e, 0.1 / T, source="Borrow PGM3 lifetime of 10 T."),
    )),
)
start: dict[Stock, Quantity] = {gfpt1: 1 * U, gfpt2: 0 * U, gnpnat1: 1 * U}
start.update(expression_birth.start)
parts = (*parts, *gfpt2_assembly.parts)
start.update(gfpt2_assembly.start)
