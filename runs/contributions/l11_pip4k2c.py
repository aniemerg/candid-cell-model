"""Compare donor choice by gamma and beta PI5P 4-kinases.

Supply an endosome-accessible gamma fraction and follow OCRL product.
Both nucleotide routes retain the same inositol backbone, transfer
one phosphate and return the matching diphosphate. Use beta's existing
lipid allocation. No reassignment of the resting ER enzyme population.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_mtmr6 import five
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l11_pip4k2b import bis
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GammaKinase(Component):
    source = (
        "Q8TBX8 RHEA:12280, PMID 26774281 apparent ATP and GTP Km "
        "31 and 389 micromolar. Assume 100 micromolar/U accessible "
        "donor, mutually exclusive nucleotide binding and equal "
        "saturated catalytic rates to isolate affinity. Choose one tenth "
        "of the beta ATP scale as an illustrative low activity. PMC5834675 "
        "implicates gamma in endosomal sorting. Assume access to the "
        "MTMR6 pool on the cytosolic face, buffered Mg and protons."
    )
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    activity = parameter(0.05 / (U * T), nonnegative=True)
    _a = atp / (0.31 * U)
    _g = gtp / (3.89 * U)
    _rate = activity * enzyme * precursor / (1 + _a + _g)
    adenine = cycle(rate=_rate * _a, per_cycle=[move(1, precursor, product), move(1, atp, adp)],
                    publish_extent=True)
    guanine = cycle(rate=_rate * _g, per_cycle=[move(1, precursor, product), move(1, gtp, gdp)],
                    publish_extent=True)


enzyme = cell.stock(cytosol, "endosomal_active_pip4k2c", U)
route = GammaKinase(enzyme=enzyme, precursor=five, product=bis, atp=atp_c, adp=adp_c, gtp=gtp, gdp=gdp)
supply = synthesis(enzyme, 0 * U / T, source="Optional recruited gamma cohort only.")
loss = degradation(enzyme, 0.05 / T, source="Assume 20 T residence as for OCRL.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {enzyme: 0 * U}
