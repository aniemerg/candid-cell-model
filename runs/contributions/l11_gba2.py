"""GBA2 returns GLTP-delivered GlcCer to Golgi ceramide and glucose.

Compare SGMS1 and CERK access at equal ATP10B and GLTP supply. A supplied
bile acid glucoside can compete for the same hydrolase in a compatible
cell. Count one glucose per hydrolysis and one ceramide per GlcCer only.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l08_gltp import golgi, GltpAccess
from runs.contributions.l08_trarg1 import glucose
from runs.contributions.l12_osbp import golgi as ceramide
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GlycosideHydrolysis(Component):
    source = (
        "Q9HCG7 RHEA:58344, PMID 9111029 glucosyl-lithocholate Km "
        "1.7 micromolar. Assume 1 U accessible conjugate per micromolar. "
        "PMID 23250757 GBA2 on cytosolic Golgi and ER faces. Assume a "
        "shared active site, 1 U half-response for membrane GlcCer, "
        "water buffered and equal 1/T turnover comparable with SGMS1. "
        "Select Golgi fraction only. Bile substrate access is conditional."
    )
    enzyme: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    cer: Stock = reads_amount(U)
    conjugate: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    half = parameter(1.7 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    _a = lipid / (1 * U)
    _b = conjugate / half
    _available = turnover * enzyme / (1 + _a + _b)
    split = cycle(rate=_available * _a,
                  per_cycle=[move(1, lipid, cer), form(1, sugar)], publish_extent=True)
    release = cycle(rate=_available * _b,
                    per_cycle=[move(1, conjugate, acid), form(1, sugar)], publish_extent=True)


enzyme = cell.stock(cytosol, "golgi_active_gba2", U)
conjugate = cell.stock(cytosol, "glucosyl_lithocholate", U)
acid = cell.stock(cytosol, "lithocholate", U)
route = GlycosideHydrolysis(enzyme=enzyme, lipid=golgi, cer=ceramide,
                           conjugate=conjugate, acid=acid, sugar=glucose)
parts: tuple[Component, ...] = (
    route, GltpAccess(pool=golgi).named("golgi_glccer_access"),
    # The ER cohort in l08b_gltp_er_face draws the same conditional
    # conjugate, so one policy sits here with its declaration.
    GltpAccess(pool=conjugate).named("glucosyl_lithocholate_access"),
    synthesis(enzyme, 0.02 * U / T, source="Assume recruitment balancing loss at 1 U."),
    degradation(enzyme, 0.02 / T, source="Borrow GLTP 50 T effective lifetime."),
)
start: dict[Stock, Quantity] = {enzyme: 1 * U, conjugate: 0 * U, acid: 0 * U}
