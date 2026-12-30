"""PRKAG1 is regulatory. Supply a finite alpha2-beta2-gamma1
cohort before phosphorylation. PMID 17873408 supports LKB1-STRAD-MO25
activation at alpha Thr172. PMID 26542978 supports AMP enhancement
of priming and near-tenfold gamma1 allostery at 5 mM ATP. Borrow
gamma2 allosteric scaling for eEF2K (PMID 14709557). No measured
isoform-specific substrate rate. Assume 1/T activation at unit ATP
and kinase before a twofold AMP boost. Keep the trimer intact
over this short pulse with no dephosphorylation or replacement."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import move
from runs.contributions.l05_ampk_eef2k import AMPKInput, marked
from runs.contributions.l10_eef2k import kinase
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l05_dtd1 import amp


class GammaOneActivation(Component):
    source = __doc__
    upstream: Stock = reads_amount(U)
    latent: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    priming = parameter(1 / (U * U * T), nonnegative=True)
    activate = cycle(
        rate=priming * upstream * latent * atp * (1 + amp / (amp + atp + 0.5 * U)),
        per_cycle=[move(1, latent, active), move(1, atp, adp)], publish_extent=True,
    )


upstream = cell.stock(cytosol, "active_lkb1_strad_mo25", U)
latent = cell.stock(cytosol, "inactive_ampk_a2b2g1", U)
active = cell.stock(cytosol, "active_ampk_a2b2g1", U)
reaction = GammaOneActivation(
    upstream=upstream,
    latent=latent,
    active=active,
    atp=atp_c,
    adp=adp_c,
    amp=amp,
)
parts: tuple[Component, ...] = (reaction, 
    AMPKInput(trimer=active, kinase=kinase, marked=marked,
              atp=atp_c, adp=adp_c, signal=amp, boost=9).named("ampk_gamma1_eef2k"),
    *(
    process for enzyme in (upstream,) for process in (
        synthesis(enzyme, 0.1 * U / T, source="Assume balanced supply at 1 U active enzyme."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    upstream: 1 * U,
    latent: 0 * U,
    active: 0 * U,
}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=latent).named("bl_l05_gamma1_latent_access"),
)
