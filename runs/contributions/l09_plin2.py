"""Optional PLIN2-coated lipid cohort using shared CMA capacity.

R-HSA-9613352 and PMID 25961502 report PLIN2 and PLIN3 recruitment
of HSPA8. Select PLIN2 because PMID 26902588 supports AMPK-dependent
phosphorylation after recognition. Use one covered TAG equivalent per
site as a replaceable exposure scale, without asserting lipid binding
stoichiometry. Use l05_pnpla2 droplet labels and l02_lamp2a docking.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import shared_draws
from runs.contributions import l02_lamp2a as cma
from runs.contributions.l05_pnpla2 import tag
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_alpha2 import active
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PerilipinRecognition(Component):
    source = (
        "Borrow induced GAPDH presentation, dissociation, docking and "
        "handoff scales from l02_lamp2a. Assume one ATP per effective "
        "AMPK-dependent mark and 1/T marking at unit kinase and ATP. "
        "This does not establish direct phosphorylation. Assume lipid "
        "exposure on extraction before lysosomal receptor binding."
    )
    covered: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    # R-HSA-9613513 specifies PRKAA2. Use the active alpha2-beta1-gamma3
    # stock as a candidate, without evidence of beta or gamma selectivity.
    # Recruitment competes with GYS1 phosphorylation by withholding kinase.
    engaged: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    # R-HSA-9613565. Keep the alpha2 complex intact after transfer
    # until release. Borrow the 0.5 T handoff time, assuming faster
    # productive release than abortive escape. No extra ATP cost.
    post_transfer: Stock = reads_amount(U)
    discharge = parameter(2 / T, nonnegative=True)
    marked: Stock = reads_amount(U)
    # R-HSA-9613666. Retain HSPA8 during cytosolic transit.
    # Assume 1 T residence on the droplet after kinase release,
    # matching receptor encounter at 1 U free LAMP2A.
    soluble: Stock = reads_amount(U)
    extraction = parameter(1 / T, nonnegative=True)
    receptor: Stock = reads_amount(U)
    ternary: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    binding = parameter(0.2 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    recruitment = parameter(1 / (U * T), nonnegative=True)
    activation = parameter(1 / (U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    handoff = parameter(2 / T, nonnegative=True)
    bind = cycle(rate=binding * covered * carrier,
                 per_cycle=[move(1, covered, bound), spend(1, carrier)])
    detach = cycle(rate=release * bound,
                   per_cycle=[move(1, bound, covered), form(1, carrier)])
    # Borrow docking and escape rates for reversible kinase encounters.
    # Bound kinase remains protected through ATP transfer until release.
    recruit = cycle(rate=recruitment * bound * kinase,
                    per_cycle=[move(1, bound, engaged), spend(1, kinase)])
    escape = cycle(rate=release * engaged,
                   per_cycle=[move(1, engaged, bound), form(1, kinase)])
    mark = cycle(rate=activation * engaged * atp,
                 per_cycle=[move(1, engaged, post_transfer), move(1, atp, adp)],
                 publish_extent=True)
    dissociate = cycle(rate=discharge * post_transfer,
                       per_cycle=[move(1, post_transfer, marked), form(1, kinase)],
                       publish_extent=True)
    extract = cycle(rate=extraction * marked,
                    per_cycle=[move(1, marked, soluble), form(1, exposed)],
                    publish_extent=True)
    dock = cycle(rate=capture * soluble * receptor,
                 per_cycle=[move(1, soluble, ternary), spend(1, receptor)],
                 publish_extent=True)
    recycle = cycle(rate=handoff * ternary,
                    per_cycle=[move(1, ternary, docked), form(1, carrier)])


covered = cell.stock(cytosol, "droplet_plin2_covered_tag", U)
bound = cell.stock(cytosol, "droplet_plin2_hspa8_tag", U)
engaged = cell.stock(cytosol, "droplet_plin2_hspa8_ampk_a2b1g3_tag", U)
post_transfer = cell.stock(cytosol, "droplet_phospho_plin2_hspa8_ampk_tag", U)
marked = cell.stock(cytosol, "droplet_phospho_plin2_hspa8_tag", U)
soluble = cell.stock(cytosol, "soluble_phospho_plin2_hspa8", U)
ternary = cell.stock(cma.lysosome, "lamp2a_phospho_plin2_hspa8", U)
docked = cell.stock(cma.lysosome, "lamp2a_phospho_plin2", U)
route = PerilipinRecognition(
    covered=covered, carrier=cma.hspa8, bound=bound, engaged=engaged, kinase=active, atp=atp_c, adp=adp_c,
    post_transfer=post_transfer, marked=marked, soluble=soluble, receptor=cma.receptor, ternary=ternary, docked=docked, exposed=tag,
)
parts: tuple[Component, ...] = (
    Access(pool=engaged).named("plin2_ampk_access"),
    route, Access(pool=bound).named("plin2_access"),
    Access(pool=cma.receptor).named("lamp2a_docking_access"),
    # Owner policy for the coat, taken by HSPA8 here and by droplet CHKA in l05_plin2_chka.
    Access(pool=covered).named("plin2_covered_access"),
)
# Compare auxilin-driven uncoating and PNPLA2 product at fixed free TAG.
# Covered, bound, engaged, post_transfer and marked retain lipid. Ternary and docked hold LAMP2A.
start: dict[Stock, Quantity] = {s: 0 * U for s in (covered, bound, engaged, post_transfer, marked, soluble, ternary, docked)}

parts = (*parts, *shared_draws(soluble))
