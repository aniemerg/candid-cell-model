"""Complete GalNAc salvage into the SLC35D1 donor pool.

l02_gm2a owns GALK2, ATP use and GalNAc-1-P. PMID 22595178 human
AGX1 supports GalNAc-1-P + UTP to UDP-GalNAc + PPi. Reuse the AGX2
low-PPi approximation and compete with that isoform for the
glycan UTP reserve and PGM3 product. Count a salvaged sugar
in either the trapped intermediate or activated donor until use.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_glycan import donor, utp
from runs.contributions.l02_gm2a import product
from runs.contributions.l02_slc35d1 import galnac_c
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l06_amdhd2 import glcnac1
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AgxOneCompetition(Component):
    source = (
        "MAR04158, PMC125729 human AGX1 binds both donors. Use the earlier "
        "PMID 9765219 eightfold AGX2 GlcNAc advantage as a sensitivity "
        "weight against l08 AGX2 at low load. Assume 1 U sugar midpoints, "
        "Mg replete and 1/T GalNAc turnover at unit UTP. At fixed PGM3 "
        "input compare UDP-GlcNAc supply to ALG13/14 during GalNAc salvage."
    )
    enzyme: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    gal: Stock = reads_amount(U)
    glc: Stock = reads_amount(U)
    udp_gal: Stock = reads_amount(U)
    udp_glc: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    relative = parameter(0.125, nonnegative=True)
    _rate = activity * enzyme * nucleotide / (1 * U + glc + gal)
    activate = cycle(rate=_rate * gal,
                     per_cycle=[move(1, nucleotide, udp_gal), spend(1, gal), form(1, released)],
                     publish_extent=True)
    alternative = cycle(rate=relative * _rate * glc,
                        per_cycle=[move(1, nucleotide, udp_glc), spend(1, glc), form(1, released)],
                        publish_extent=True)


agx1 = cell.stock(cytosol, "active_uap1_agx1", U)
reaction = AgxOneCompetition(enzyme=agx1, nucleotide=utp, gal=product, glc=glcnac1,
                             udp_gal=galnac_c, udp_glc=donor, released=ppi)
parts: tuple[Component, ...] = (
    reaction,
    Access(pool=glcnac1).named("agx_glcnac1_access"),
    Access(pool=utp).named("glycan_utp_access"),
    synthesis(agx1, 0.1 * U / T, source="Assume equal AGX1 and AGX2 supply."),
    degradation(agx1, 0.1 / T, source="Borrow AGX2 10 T lifetime."),
)
start: dict[Stock, Quantity] = {agx1: 1 * U}
