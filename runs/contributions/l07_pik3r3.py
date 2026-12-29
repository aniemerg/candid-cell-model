"""Q92569. A p55gamma-p110 cohort competes for phosphorylated IRS1.

PMID 7542745, mammalian p55PIK interaction assays, supports stable
p110 association and insulin-dependent recruitment to IRS1. Assume
access to the existing single pY612 site, without inferring exclusive
site preference. Use intact complexes distinct from the p85alpha
cohort. Assume only the docked form has access to membrane PIP2.

Hold total class IA input fixed and replace a portion of mobile
p85-p110 with p55gamma-p110. Compare diversion to TEK and PIP3
for ARAP2 at fixed insulin. Each contact protects one IRS1 phosphate
from TNS2. Each transfer yields one PIP3 and ADP, retaining the
docked enzyme until dissociation. Do not count regulatory chains
alone as active catalytic units.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, reads_amount
from runs.contributions import l01_tns2 as irs
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class P55Signal(Component):
    source = "Borrow the p85 cohort conversion coefficient from TEK, 1/(U² T). Proton implicit."
    docked: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    signal = cycle(rate=irs.path.conversion * docked * lipid * atp,
                   per_cycle=[move(1, lipid, product), move(1, atp, adp)], publish_extent=True)


mobile = cell.stock(cytosol, "mobile_p55gamma_p110", U)
bound = cell.stock(cytosol, "irs1_py612_p55gamma_p110", U)
parts: tuple[Component, ...] = (
    irs.EffectorBinding(site=irs.marked, free=mobile, bound=bound).named("irs1_p55gamma"),
    P55Signal(docked=bound, lipid=irs.pip2, product=irs.pip3, atp=irs.atp_c, adp=irs.adp_c),
    RemodelerAccess(pool=mobile).named("mobile_p55gamma_access"),
    synthesis(mobile, 0 * U / T, source="Optional supply of assembled p55gamma-p110."),
    degradation(mobile, 0.1 / T, source="Assume 10 T mobile lifetime and protection during docking."),
)
start: dict[Stock, Quantity] = {mobile: 0 * U, bound: 0 * U}
