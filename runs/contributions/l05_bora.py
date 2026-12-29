"""Q6PGQ7 BORA. Occupying Aurora A makes the kinase that activates PLK1.

Optional G2/M cohort, all stocks empty in the default interphase cell.
Add Bora, latent PLK1, eligible Aurora A (l09_fbxl7) and cyclin B1-CDK1
(l06_ireb2) together. Compare active PLK1 at equal Aurora A with and
without Bora.

Physical interaction: Bora binds Aurora A (Hutterer et al. 2006,
PMID 16890155). Resolve it as a counted 1:1 complex drawn from the same
free Aurora A that TPX2 (l01_tacc3), ALADIN and the disposal routes use.

Demonstrated change in activity: Aurora A with Bora phosphorylates PLK1
Thr210 in vitro, and Bora depletion lowers that mark in G2 cells (Seki
et al. 2008, PMID 18566290; Macurek et al. 2008, PMID 18615013). Aurora
A alone was a poor Thr210 kinase in those assays, taken here as zero.
CDK1 phosphorylation of Bora is needed for that activity (Thomas et al.
2016, Cell Rep 15:510, cyclin B-CDK1 in vitro). Only the complex of
primed Bora catalyzes the transfer and it is retained.

Return path: active PLK1 phosphorylates Bora and SCF-betaTrCP removes it
(Chan et al. 2008, PMID 18521620; Seki et al. 2008, PMID 18378770).
Marking the complex frees its Aurora A for the spindle partners.

Product enters l01_gravin mobile active PLK1, read by its mitotic users.
All amounts and rates are illustrative and untested.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    reads_amount, spend,
)
from runs.contributions.l01_gravin import free as plk1
from runs.contributions.l06_ireb2 import pair
from runs.contributions.l09_fbxl7 import client as aurka
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BoraAurora(Component):
    source = (
        "Q6PGQ7, PMID 16890155, 18566290, 18615013, 18521620. No rate "
        "is converted from the purified kinase assays. Borrowed: gravin "
        "1/(U² T) CDK1 priming and phosphotransfer at unit partners and "
        "ATP, TPX2 1/(U T) binding and 2 T residence (l01_tacc3). "
        "Assumed: one priming event stands for the several CDK1 sites, "
        "no dephosphorylation in this pulse, and PLK1 marking of Bora "
        "four times slower than Thr210 transfer so activation precedes "
        "Bora loss. One ATP per phosphate."
    )
    cdk: Stock = reads_amount(U)
    naive: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    latent: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    priming = parameter(1 / (U * U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    marking = parameter(0.25 / (U * U * T), nonnegative=True)
    prime = cycle(rate=priming * cdk * naive * atp,
                  per_cycle=[move(1, naive, primed), move(1, atp, adp)])
    bind = cycle(rate=binding * primed * kinase,
                 per_cycle=[move(1, primed, paired), spend(1, kinase)])
    unbind = cycle(rate=release * paired,
                   per_cycle=[move(1, paired, primed), form(1, kinase)])
    # Catalysis by the complex. Bora and Aurora A are both retained.
    activate = cycle(rate=transfer * paired * latent * atp,
                     per_cycle=[move(1, latent, active), move(1, atp, adp)],
                     publish_extent=True)
    # Active PLK1 is read as the catalyst of Bora marking, not consumed.
    mark_paired = cycle(rate=marking * active * paired * atp,
                        per_cycle=[move(1, paired, marked), form(1, kinase), move(1, atp, adp)],
                        publish_extent=True)
    mark_primed = cycle(rate=marking * active * primed * atp,
                        per_cycle=[move(1, primed, marked), move(1, atp, adp)])


naive, primed, paired, latent, marked = (
    cell.stock(cytosol, name, U) for name in (
        "g2_bora", "bora_cdk1_primed", "bora_aurka", "latent_plk1_t210", "bora_plk1_degron_marked",
    )
)
route = BoraAurora(
    cdk=pair, naive=naive, primed=primed, kinase=aurka, paired=paired,
    latent=latent, active=plk1, marked=marked, atp=atp_c, adp=adp_c,
).named("l05b_bora_aurka_plk1")
parts: tuple[Component, ...] = (
    route,
    synthesis(naive, 0 * U / T, source="Optional G2 Bora supply. No Translation makes it."),
    degradation(naive, 0.1 / T, source="Assumed basal loss, borrowing the 10 T PLK1 lifetime."),
    synthesis(latent, 0 * U / T, source="Optional G2 supply of Thr210-unphosphorylated PLK1."),
    degradation(latent, 0.1 / T, source="Match l01_gravin active PLK1 so the mark does not set lifetime."),
    degradation(
        marked, 0.5 / T,
        source="Assumed 2 T removal. Lumps SCF-betaTrCP ubiquitination and the proteasome.",
    ),
    Access(pool=naive).named("l05b_bora_access"),
    Access(pool=latent).named("l05b_latent_plk1_access"),
)
# Primed and paired Bora leave only through PLK1 marking in this pulse.
start: dict[Stock, Quantity] = {s: 0 * U for s in (naive, primed, paired, latent, marked)}
