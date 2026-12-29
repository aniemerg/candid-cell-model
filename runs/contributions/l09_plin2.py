"""Optional PLIN2-coated lipid cohort using shared CMA capacity.

R-HSA-9613352 and PMID 25961502 report PLIN2 and PLIN3 recruitment
of HSPA8. Select PLIN2 because PMID 26902588 supports AMPK-dependent
phosphorylation after recognition. Use one covered TAG equivalent per
site as a replaceable exposure scale, without asserting lipid binding
stoichiometry. Use l05_pnpla2 droplet labels and l02_lamp2a docking.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l02_lamp2a as cma
from runs.contributions.l05_pnpla2 import tag
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_ampk import active
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PerilipinRecognition(Component):
    source = (
        "Borrow induced GAPDH presentation, dissociation, docking and "
        "handoff scales from l02_lamp2a. Assume one ATP per effective "
        "AMPK-dependent mark and 1/T marking at unit kinase and ATP. "
        "This does not establish direct phosphorylation. Assume lipid "
        "exposure upon extraction to the lysosomal receptor."
    )
    covered: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    ternary: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    binding = parameter(0.2 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activation = parameter(1 / (U * U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    handoff = parameter(2 / T, nonnegative=True)
    bind = cycle(rate=binding * covered * carrier,
                 per_cycle=[move(1, covered, bound), spend(1, carrier)])
    detach = cycle(rate=release * bound,
                   per_cycle=[move(1, bound, covered), form(1, carrier)])
    mark = cycle(rate=activation * kinase * bound * atp,
                 per_cycle=[move(1, bound, marked), move(1, atp, adp)])
    dock = cycle(rate=capture * marked * receptor,
                 per_cycle=[move(1, marked, ternary), spend(1, receptor), form(1, exposed)],
                 publish_extent=True)
    recycle = cycle(rate=handoff * ternary,
                    per_cycle=[move(1, ternary, docked), form(1, carrier)])


covered = cell.stock(cytosol, "droplet_plin2_covered_tag", U)
bound = cell.stock(cytosol, "droplet_plin2_hspa8_tag", U)
marked = cell.stock(cytosol, "droplet_phospho_plin2_hspa8_tag", U)
ternary = cell.stock(cma.lysosome, "lamp2a_phospho_plin2_hspa8", U)
docked = cell.stock(cma.lysosome, "lamp2a_phospho_plin2", U)
route = PerilipinRecognition(
    covered=covered, carrier=cma.hspa8, bound=bound, kinase=active, atp=atp_c, adp=adp_c,
    marked=marked, receptor=cma.receptor, ternary=ternary, docked=docked, exposed=tag,
)
parts: tuple[Component, ...] = (
    route, Access(pool=bound).named("plin2_access"),
    Access(pool=cma.receptor).named("lamp2a_docking_access"),
)
# Compare auxiliary uncoating and PNPLA2 product at fixed free TAG.
# Covered, bound and marked retain lipid. Ternary and docked hold LAMP2A.
start: dict[Stock, Quantity] = {s: 0 * U for s in (covered, bound, marked, ternary, docked)}
