"""N-glycolyl amino sugars drain to glucosamine 6-phosphate and glycolate.

Reactome R-HSA-6803789, cytosol, AMDHD2 Q9Y303. PMID 22692205, human
cells, murine cytosolic extracts and recombinant human enzymes:
preloaded Neu5Gc is eliminated through N-glycolylmannosamine,
N-glycolylglucosamine and its 6-phosphate, and the irreversible
de-N-glycolylation gives glycolate and glucosamine 6-phosphate. The
earlier steps are partly reversible. Humans lack CMAH, so the only
source is the optional external Neu5Gc pool of l03_npl.

l03_npl stopped at ManNGc. Carry it through the three enzymes the
cell already has for the N-acetyl sugars. RENBP epimerizes ManNGc,
NAGK phosphorylates GlcNGc, AMDHD2 removes the glycolyl group.

Limits. ManNGc supply from NPL, optional RENBP (absent by default,
so the route is closed without it), NAGK with ATP, and AMDHD2, each
also occupied by its N-acetyl substrate. Next uses. Glucosamine
6-phosphate joins the pool that GNPDA1 and GNPDA2 deaminate and the
hexosamine route reuses. Glycolate joins the cytosolic pool that
GRHPR and peroxisomal HAO1 exchange with glyoxylate.

Supply Neu5Gc and RENBP and compare glycolate and GlcN-6-P output at
0 and 1 U AMDHD2. One hexosamine skeleton per ManNGc, GlcNGc,
GlcNGc-6-P or GlcN-6-P. One C2 per glycolate. One ATP per
phosphorylation. Implemented from the equations. No run has
exercised this module.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l03_npl import mannac, manngc
from runs.contributions.l06_amdhd2 import amdhd2, glcn6
from runs.contributions.l06_renbp import active as renbp
from runs.contributions.l09_hexb import kinase as nagk, sugar as glcnac
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_grhpr import alcohol as glycolate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GlycolylSugarRoute(Component):
    source = (
        "PMID 22692205 shows each activity with recombinant human enzyme "
        "but gives no constants used here. Assume the N-glycolyl sugars "
        "bind and turn over like their N-acetyl counterparts. RENBP "
        "follows l06_renbp, 1 mM/U, half points 12.8 U for the manno and "
        "21.3 U for the gluco form, ATP as effector at 0.13 U and 1/T per "
        "site, with the N-acetyl sugars occupying the same sites. NAGK "
        "follows l09_hexb at 1/(U U T) and AMDHD2 follows l06_amdhd2 at "
        "1/(U T). The glycolyl sugars are a tracer load. Their "
        "displacement of the N-acetyl substrates on NAGK and AMDHD2 is "
        "neglected, so those modules are unchanged. Enzymes are read and "
        "retained. Water and protons buffered."
    )
    epimerase: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    hydrolase: Stock = reads_amount(U)
    manno: Stock = reads_amount(U)
    gluco: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    amine: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    acetyl_manno: Stock = reads_amount(U)
    acetyl_gluco: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    manno_half = parameter(12.8 * U, within=(0.001, 1000))
    gluco_half = parameter(21.3 * U, within=(0.001, 1000))
    effector_half = parameter(0.13 * U, within=(0.001, 1000))
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    removal = parameter(1 / (U * T), nonnegative=True)
    _sites = turnover * epimerase * atp / (effector_half + atp) / (
        1 + (manno + acetyl_manno) / manno_half + (gluco + acetyl_gluco) / gluco_half)
    toward_gluco = flow(source=manno, target=gluco, rate=_sites * manno / manno_half,
                        publish_total=True)
    toward_manno = flow(source=gluco, target=manno, rate=_sites * gluco / gluco_half,
                        publish_total=True)
    trap = cycle(rate=transfer * kinase * gluco * atp,
                 per_cycle=[move(1, gluco, phosphate), move(1, atp, adp)], publish_extent=True)
    deglycolylate = cycle(rate=removal * hydrolase * phosphate,
                          per_cycle=[spend(1, phosphate), form(1, amine), form(1, acid)],
                          publish_extent=True)


glcngc = cell.stock(cytosol, "glcngc", U)
glcngc6p = cell.stock(cytosol, "glcngc_6p", U)
parts: tuple[Component, ...] = (
    GlycolylSugarRoute(epimerase=renbp, kinase=nagk, hydrolase=amdhd2, manno=manngc,
                       gluco=glcngc, phosphate=glcngc6p, amine=glcn6, acid=glycolate,
                       acetyl_manno=mannac, acetyl_gluco=glcnac, atp=atp_c,
                       adp=adp_c).named("l10_glycolyl_sugar_route"),
    Access(pool=glcngc).named("l10_glcngc_access"),
)
start: dict[Stock, Quantity] = {glcngc: 0 * U, glcngc6p: 0 * U}
