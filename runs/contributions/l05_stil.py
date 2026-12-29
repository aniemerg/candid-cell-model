"""Q15468 STIL. Cyclin B-CDK1 on STIL keeps PLK4 and SAS-6 off it.

Partner checked: CDK1. Zitouni et al. 2016 (Curr Biol 26:1127, human
cells and binding assays): cyclin B-CDK1 binds STIL in mitosis on the
region PLK4 uses, so the PLK4-STIL complex and STIL phosphorylation
appear only when CDK1 activity falls at mitotic exit.

Physical interaction, resolved as a counted STIL state: masked STIL
with cyclin B-CDK1 bound. Demonstrated change in activity: masked STIL
is not engaged or phosphorylated by PLK4, so SAS-6 is not recruited.
That exclusion is the reported result. Its strict form here, with no
PLK4 access at all while masked, is the limiting case.

Downstream steps, each supported separately. PLK4 binds the STIL
coiled coil and phosphorylates the STAN motif, and the phosphorylated
motif binds SAS-6 (Ohta et al. 2014, Nat Commun 5:5267; Moyer et al.
2015, J Cell Biol 209:863). GO:0051298 IDA (PMID 22349705) ties STIL to
centrosome duplication.

Reuse: STIL released by the SFI1-USP9X route (l01_sfi1), which had no
consumer, cyclin B1-CDK1 of l06_ireb2, untagged SASS6 of l05_cenatac
and cytosolic ATP. SAS-6 held by primed STIL is outside the APC-FZR1
tagging pool of l05_cenatac until it leaves, an implied protection
that is assumed, not shown. No centriole count is inferred.

Optional mitotic-exit cohort, empty by default. Compare seeded
STIL-SAS-6 and residual SASS6 tagging at equal STIL, PLK4 and SASS6
across cyclin B1-CDK1. Illustrative, untested.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    reads_amount, spend,
)
from runs.contributions.l01_sfi1 import free as stil
from runs.contributions.l05_cenatac import chain
from runs.contributions.l06_ireb2 import pair
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class StilLicensing(Component):
    source = (
        "Q15468, Curr Biol 26:1127, Nat Commun 5:5267, J Cell Biol "
        "209:863. No affinity or rate is converted from those assays. "
        "Assumed: 1/(U T) encounters and 2 T residence on every "
        "contact, 1/(U T) STAN phosphorylation inside the PLK4 complex "
        "at unit ATP with one ATP per event, no dephosphorylation in "
        "this pulse. CDK1 is read and not debited: its copy number is "
        "taken to be far above STIL, so masking does not lower the "
        "kinase available to its other substrates."
    )
    client: Stock = reads_amount(U)
    cdk: Stock = reads_amount(U)
    masked: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    cartwheel: Stock = reads_amount(U)
    seeded: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    masking = parameter(1 / (U * T), nonnegative=True)
    unmasking = parameter(0.5 / T, nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    mask = cycle(rate=masking * client * cdk, per_cycle=[move(1, client, masked)],
                 publish_extent=True)
    unmask = cycle(rate=unmasking * masked, per_cycle=[move(1, masked, client)])
    engage = cycle(rate=binding * client * kinase,
                   per_cycle=[move(1, client, docked), spend(1, kinase)])
    disengage = cycle(rate=release * docked,
                      per_cycle=[move(1, docked, client), form(1, kinase)])
    # PLK4 stays in the complex. Only the STAN mark changes.
    prime = cycle(rate=transfer * docked * atp,
                  per_cycle=[move(1, docked, primed), move(1, atp, adp)], publish_extent=True)
    seed = cycle(rate=binding * primed * cartwheel,
                 per_cycle=[move(1, primed, seeded), spend(1, cartwheel)], publish_extent=True)
    unseed = cycle(rate=release * seeded,
                   per_cycle=[move(1, seeded, primed), form(1, cartwheel)])


masked, plk4, docked, primed, seeded = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "stil_cyclin_b_cdk1_masked", "centriolar_active_plk4", "stil_plk4",
        "stil_pstan_plk4", "stil_pstan_plk4_sass6",
    )
)
route = StilLicensing(
    client=stil, cdk=pair, masked=masked, kinase=plk4, docked=docked, primed=primed,
    cartwheel=chain[0], seeded=seeded, atp=atp_c, adp=adp_c,
).named("l05b_stil_cdk1_plk4_sass6")
parts: tuple[Component, ...] = (
    route,
    synthesis(plk4, 0 * U / T, source="Optional active PLK4 input. No Translation makes it."),
    degradation(plk4, 0.1 / T, source="Assumed 10 T free PLK4 lifetime. Lumps autophosphorylation-driven loss."),
    Access(pool=plk4).named("l05b_plk4_access"),
    # SAS-6 release here and CPAP wall capture in l01b_stil_cpap both draw on seeded STIL.
    Access(pool=seeded).named("stil_pstan_plk4_sass6_access"),
)
# Primed STIL keeps its PLK4 and its mark for the rest of this pulse.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
