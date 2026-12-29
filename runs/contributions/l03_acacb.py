"""MAR20112 O00763 RHEA:11308, PMID 16854592. Recombinant enzyme apparent
Km 120 micromolar ATP and 58 micromolar acetyl-CoA. PMID 10677481
supports mitochondrial association near CPT1. Treat active ACC2 as
biotin-loaded, citrate-permissive sites facing the cytosol. Separate
a short-lived local product from bulk cytosolic malonyl-CoA and
exclude matrix MCAT. No transport through the inner membrane.

The citrate-permissive assumption is now qualified by the Spot14/Mig12
restraint measured on human ACC2 (Park, Hwang, Makishima and colleagues
2013, J Mol Recognit 26(12):679-88, doi:10.1002/jmr.2313, PMID 24277613),
read from the complex pool l10_mid1ip1 owns. What another component
sees: less local malonyl-CoA means fewer occupied CPT1 sites here and
less bulk malonyl-CoA for FASN and the elongases, so a rise in THRSP
that pulls MIG12 into the complex releases CPT1 for fatty acid entry
while taking activation away from ACC1 at the same time.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_naa80 import donor
from runs.contributions.l02_fasn import malonyl
from runs.contributions.l03_bbox1 import cpt1
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_mid1ip1 import pair
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_aqp6 import bicarbonate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SurfaceACC2(Component):
    source = (
        "Set 100 micromolar/U locally for ATP and acetyl-CoA. Assume "
        "1 U bicarbonate half response, maximum one turnover/T and "
        "one inhibitory site per CPT1 equivalent. Match local mixing "
        "and capture at unit CPT1 to the 1/T release hazard. Follow "
        "first escape to bulk only. Buffer protons."
    )
    enzyme: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    inhibited: Stock = reads_amount(U)
    bulk: Stock = reads_amount(U)
    # Two equal saturated waits. Double each half-step constant
    # to recover the apparent Km when all other inputs saturate.
    ka = parameter(2.4 * U, within=(0.001, 1000))
    kc = parameter(1.16 * U, within=(0.001, 1000))
    turnover = parameter(2 / T, nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    mixing = parameter(1 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(local, capacity=limit * local, grant=proportional)
    # R-HSA-8876889 names MID1IP1 and THRSP as regulators of this step, and
    # PMID 24277613 measured them on human ACC2: the Spot14/Mig12
    # heterocomplex restrained citrate-induced polymerization and catalytic
    # function and prevented the nucleation step, while the oligomeric form
    # did so only partially. So here it is the complex, not free MIG12, that
    # acts, and the direction is opposite to the free-MIG12 activation of
    # ACC1 in l05_acaca; the two come from different experiments and no
    # common mechanism is claimed. l10_mid1ip1 owns the complex pool and
    # this file only reads it, so no allocation is taken. The 1 U
    # half-restraint is assumed and replaceable: the paper reports no
    # constant. At zero complex the factor is 1 and nothing changes.
    restraint: Stock = reads_amount(U)
    restraint_half = parameter(1 * U, within=(0.001, 1000))
    _restrained = 1 / (1 + restraint / restraint_half)
    carboxylate = cycle(
        rate=turnover * _restrained * enzyme * atp / (ka + atp) * carbon / (2 * U + carbon),
        per_cycle=[spend(1, enzyme), spend(1, carbon), spend(1, atp),
                   form(1, charged), form(1, adp), form(1, pi)],
        publish_extent=True,
    )
    transfer = cycle(
        rate=turnover * _restrained * charged * acetyl / (kc + acetyl),
        per_cycle=[spend(1, charged), spend(1, acetyl), form(1, local), form(1, enzyme)],
        publish_extent=True,
    )
    bind = cycle(rate=binding * free * local,
                 per_cycle=[spend(1, free), spend(1, local), form(1, inhibited)])
    leave = cycle(rate=release * inhibited,
                  per_cycle=[spend(1, inhibited), form(1, local), form(1, free)])
    disperse = flow(source=local, target=bulk, rate=mixing * local, publish_total=True)


active = cell.stock(cytosol, "outer_surface_active_acc2", U)
loaded = cell.stock(cytosol, "outer_surface_acc2_carboxybiotin", U)
local = cell.stock(cytosol, "nascent_acc2_malonyl_coa", U)
bound = cell.stock(cytosol, "cpt1_malonyl_coa", U)
route = SurfaceACC2(enzyme=active, charged=loaded, acetyl=donor, carbon=bicarbonate, atp=atp_c, adp=adp_c,
                    pi=phosphate_c, local=local, free=cpt1, inhibited=bound, bulk=malonyl,
                    restraint=pair)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Conditional outer-membrane ACC2 supply."),
    # Mathieson PMID 29449567 row 6563 human hepatocytes,
    # 39.699 and 46.026 h. Use mean as resting proxy at 10 min/T.
    # Assume AMPK and loss access only between complete cycles.
    degradation(active, 0.693147 / (42.8625 * 6 * T), source="Hepatocyte ACC2 proxy."),
)
# Low acetyl-CoA can retain one bicarbonate carbon per loaded
# site after ATP use, delaying CPT1 suppression. Local +
# bound + cumulative dispersion counts all malonyl-CoA produced here.
start: dict[Stock, Quantity] = {loaded: 0 * U, active: 0 * U, local: 0 * U, bound: 0 * U}
