"""Q32P44 with P23258. PMID 30723163, HeLa mitosis: EML3 binds
spindle microtubules and recruits augmin and gamma-TuRC for
microtubule-based nucleation. CDK1 phosphorylation of EML3 Thr881
promotes these associations, and loss of EML3 or a T881A change
lowers spindle augmin, gamma-tubulin and microtubule density.

The state that matters is lattice-bound pThr881 EML3. It recruits
one augmin and then holds one assembled gamma ring, which nucleates
from soluble dimers. The responding substrate is soluble tubulin.
Gamma-tubulin joins through augmin on EML3. Direct TUBG1:EML3
contact is not required here. Spindle augmin and recruitable gamma
are the pools l12_tpx2 uses, so the TPX2 and EML3 branch routes
compete for both, and NME7, BRSK1 and POC5 see less free gamma.

Off without assembled mitotic CDK1 and EML3. At fixed augmin and
gamma vary EML3 or CDK1. Compare branch growth by both routes and
soluble dimers. Count marked EML3 in free, site and branch states,
one ATP-derived phosphate each, one augmin per site or branch and
14 gamma per branch. No phosphatase acts in this short pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_nme7 import RingActivation
from runs.contributions.l05_brsk1 import gamma
from runs.contributions.l06_ift74 import polymer, soluble
from runs.contributions.l06_ireb2 import pair
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l12_tpx2 import augmin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Eml3Recruitment(Component):
    source = (
        "PMID 30723163 gives the kinase, the site and the direction "
        "of recruitment, no rate constants. Assumed: only marked "
        "EML3 recruits augmin, 1/(U^2 T) CDK1 transfer at unit ATP "
        "as for Kid Thr463, lattice sampling with half recruitment "
        "at 1 U polymer, 1/(U T) encounter and 2 T residence as "
        "for the TPX2 branch site. One augmin per marked EML3 unit. "
        "EML3 oligomeric state is not resolved."
    )
    cdk: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    augmin: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    write = cycle(rate=transfer * cdk * free * atp,
                  per_cycle=[move(1, free, marked), move(1, atp, adp)], publish_extent=True)
    build = cycle(rate=association * marked * augmin * lattice / (1 * U + lattice),
                  per_cycle=[move(1, marked, site), spend(1, augmin)])
    detach = cycle(rate=off * site, per_cycle=[move(1, site, marked), form(1, augmin)])


free, marked, site, branch = states = tuple(cell.stock(cytosol, name, U) for name in (
    "mitotic_eml3", "eml3_pthr881", "lattice_eml3_pthr881_augmin",
    "lattice_eml3_pthr881_augmin_gamma_ring",
))
parts: tuple[Component, ...] = (
    Eml3Recruitment(cdk=pair, free=free, marked=marked, augmin=augmin, lattice=polymer,
                    site=site, atp=atp_c, adp=adp_c).named("l01_eml3_augmin_recruitment"),
    RingActivation(enzyme=site, gamma=gamma, occupied=branch, dimers=soluble,
                   lattice=polymer, gain=1).named("l01_eml3_branch_growth"),
    Access(pool=free).named("l01_mitotic_eml3_access"),
    synthesis(free, 0 * U / T, source="Optional mitotic EML3 supply."),
    degradation(free, 0.05 / T, source="Assume 20 T free lifetime as for free TUBG1."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
