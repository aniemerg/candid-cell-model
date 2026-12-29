"""GFPT1 and GNPNAT1 supply GlcNAc-6-P for PGM3 and UAP1.

Q06210 RHEA:13237. Human GFAT1 assays (PMIDs 32019926, 35229715)
motivate apparent glutamine and F6P Km of 1.1 and 0.08 mM and
UDP-GlcNAc feedback. Use 1 mM/U locally as in l10_gnpda1. Transfer
one amide nitrogen. Glucosamine 6-P can return to F6P via GNPDA1 or
receive one acetyl group from acetyl-CoA (GNPNAT1 EC 2.3.1.4).
AMDHD2 can remove the acetyl group again as acetate.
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
from runs.protein_turnover import degradation, synthesis


class HexosamineSupply(Component):
    source = (
        "Assume independent saturation, no uncoupled glutamine hydrolysis, "
        "and half inhibition at 1 U UDP-GlcNAc. Match GNPDA1 maximum "
        "of 1/T and assume 1 U/T acetylation at unit inputs."
    )
    amidase: Stock = reads_amount(U)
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
    aminate = cycle(
        rate=turnover * amidase * fructose / (0.08 * U + fructose)
        * gln / (1.1 * U + gln) * (1 * U / (1 * U + feedback)),
        per_cycle=[move(1, fructose, amino), move(1, gln, glu)],
        publish_extent=True,
    )
    acetylate = cycle(
        rate=transfer * transferase * acyl * amino,
        per_cycle=[move(1, acyl, coa), move(1, amino, product)],
        publish_extent=True,
    )


gfpt1 = cell.stock(cytosol, "active_gfpt1", U)
gnpnat1 = cell.stock(cytosol, "active_gnpnat1", U)
reaction = HexosamineSupply(
    amidase=gfpt1, transferase=gnpnat1, fructose=f6p, gln=glutamine, glu=glutamate,
    amino=glcn6, acyl=acetyl, coa=coa, product=phosphate, feedback=donor,
)
parts: tuple[Component, ...] = (
    reaction, Access(pool=glcn6).named("glcn6p_access"),
    *(p for e in (gfpt1, gnpnat1) for p in (
        synthesis(e, 0.1 * U / T, source="Assume 1 U active supply as for PGM3."),
        degradation(e, 0.1 / T, source="Borrow PGM3 lifetime of 10 T."),
    )),
)
start: dict[Stock, Quantity] = {gfpt1: 1 * U, gnpnat1: 1 * U}
