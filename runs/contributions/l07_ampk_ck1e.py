"""Energy-responsive CK1epsilon enters the existing PER2 degron route.

R-HSA-9859709, PMID 17525164. Borrow the direction of S389 activation
and PER2 turnover from rodent cells. Choose the primed cytosolic
alpha2-beta2-gamma1 trimer conditionally with alpha2 catalytic.
PMID 35579278 EV2 Tab3 primary human hepatocyte medians of 30,800
alpha2 and 394,000 beta2 copies per cell bound the possible number
of such trimers by alpha2 at these totals. No ploidy, free fraction,
gamma1 abundance or conversion into U assumed from those medians.

At equal PER2 and free CK1epsilon compare low and high AMP with a
latent trimer pulse. Follow tagged PER2 and free PER repression.
Each modification costs one ATP. Both forms dock with equal affinity,
retain their own phosphate state through catalysis and return one
kinase per released client. Count each docked state in PER and CK1
totals. Omit S389 reversal over the short pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l07_ck1e as ck
from runs.contributions.l05_ampk_eef2k import AMPKInput
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l05_gamma1 import active
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class Ck1eActivation(AMPKInput):
    source = (
        "PMID 17525164. Borrow eEF2K scale 0.4/(U² T) and gamma1 "
        "tenfold AMP ceiling at high AMP (PMID 26542978)."
    )


class FasterTransfer(ck.DegronTransfer):
    source = "PMID 17525164. Assume twofold gain to 2/(U T) without changing docking."


marked = cell.stock(cytosol, "csnk1e_s389p", U)
bound = cell.stock(cytosol, "csnk1e_s389p_per2", U)
start: dict[Stock, Quantity] = {marked: 0 * U, bound: 0 * U}
parts: tuple[Component, ...] = (
    Ck1eActivation(trimer=active, kinase=ck.kinase, marked=marked,
                   atp=atp_c, adp=adp_c, signal=amp, boost=9),
    ck.Per2Docking(reader=marked, free=ck.per, bound=bound).named("csnk1e_s389p_docking"),
    FasterTransfer(bound=bound, enzyme=marked, primed=ck.client,
                   atp=atp_c, adp=adp_c, transfer=2 / (U * T)),
    RemodelerAccess(pool=marked).named("csnk1e_s389p_access"),
    RemodelerAccess(pool=bound).named("csnk1e_s389p_bound_access"),
    degradation(marked, 0.1 / T, source="Match basal free CK1epsilon 10 T lifetime."),
)
