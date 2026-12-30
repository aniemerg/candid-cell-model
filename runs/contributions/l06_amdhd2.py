"""Compare deacetylation on and off at equal HEXB salvage input.

Each GlcNAc-6-P becomes one GlcN-6-P plus acetate or one GlcNAc-1-P
available for UAP1. No direct substitution for mature UDP-GlcNAc.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend
from runs import expression_sources
from runs.contributions.l06_acy1 import acetate
from runs.contributions.l09_hexb import phosphate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HexosaminePartition(Component):
    source = (
        "Q9Y303 row 773129 (IDA), PMID 35229715 human AMDHD2 structure "
        "and PMC10138107 support a dimeric active pool. Human PGM3 "
        "UniProt O95394 directs the same substrate toward UDP-GlcNAc. "
        "Assume buffered water and metal, net forward PGM3 flux over "
        "the pulse and equal 1/T fractional rates at unit catalysts. "
        "Share excess substrate demand proportionally above 3/T."
    )
    hydrolase: Stock = reads_amount(U)
    mutase: Stock = reads_amount(U)
    glcnac6: Stock = reads_amount(U)
    glcnac1: Stock = reads_amount(U)
    glcn6: Stock = reads_amount(U)
    acetate: Stock = reads_amount(U)
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(glcnac6, capacity=ceiling * glcnac6, grant=proportional)
    activity = parameter(1 / (U * T), nonnegative=True)
    rearrangement = parameter(1 / (U * T), nonnegative=True)
    remove = cycle(rate=activity * hydrolase * glcnac6,
                   per_cycle=[spend(1, glcnac6), form(1, glcn6), form(1, acetate)],
                   publish_extent=True)
    convert = flow(source=glcnac6, target=glcnac1, rate=rearrangement * mutase * glcnac6, publish_total=True)


amdhd2 = cell.stock(cytosol, "active_amdhd2_dimer", U)
pgm3 = cell.stock(cytosol, "active_pgm3", U)
glcnac1 = cell.stock(cytosol, "glcnac_1p", U)
glcn6 = cell.stock(cytosol, "glcn_6p", U)
route = HexosaminePartition(
    hydrolase=amdhd2, mutase=pgm3, glcnac6=phosphate, glcnac1=glcnac1, glcn6=glcn6, acetate=acetate,
)
parts: tuple[Component, ...] = (
    route,
    *(synthesis(e, 0.1 * U / T, source="Assume balanced active supply at 1 U.")
      for e in (amdhd2, pgm3)),
    *(degradation(e, 0.1 / T, source="Borrow synthetic HEXB 10 T lifetime.")
      for e in (amdhd2, pgm3)),
)
start: dict[Stock, Quantity] = {amdhd2: 1 * U, pgm3: 1 * U, glcnac1: 0 * U, glcn6: 0 * U}


# PGM3 (UniProt O95394, RHEA:23804) supplies the cytosol pool read by HexosaminePartition.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_pgm3 = measured_lifetime("PGM3", pgm3)
parts = life_pgm3.renew(parts)
start.update(life_pgm3.start)
expression_birth = expression_sources.replace_supply(
    parts, "PGM3", life_pgm3.arrival, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
