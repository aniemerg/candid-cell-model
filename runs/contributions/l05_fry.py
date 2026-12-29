"""Q5TBA9 FRY (furry). A mitotic scaffold that brings latent PLK1 and
Aurora A together, beside the Bora route.

UniProt Q5TBA9 with PMID 22753416 (Ikeda et al., J Biol Chem 2012,
human cells and purified proteins). Physical interactions: FRY
phosphorylated by CDK1 (Thr2508 by similarity) binds PLK1 in mitotic
and not interphase cells, and FRY also binds AURKA. Demonstrated
change in activity: FRY promotes PLK1 activity at spindle poles in
early mitosis and enhances Aurora A-mediated PLK1 phosphorylation.
That it does so as a scaffold holding both kinases is the entry's
"may" and is taken here as the working mechanism.

Occupancy: CDK1-primed FRY holds one latent PLK1 of l05_bora, then
one free mitotic Aurora A of l09_fbxl7. Each is counted in the
complex and withdrawn while held: latent PLK1 from Bora:Aurora A,
and Aurora A from TPX2, Bora, ALADIN, SUMO and the disposal routes.
Activity: only the three-part complex transfers the Thr210
phosphate, with one ATP, then releases active PLK1 into the mobile
pool of l01_gravin together with Aurora A and the primed scaffold.
Holding without Aurora A changes no activity.

Mitotic cohort: nothing happens without cyclin B1-CDK1, latent PLK1
and Aurora A, all empty in the default interphase cell. With those
supplied as in l05_bora, compare active PLK1 with and without Bora
and as FRY varies, and TPX2:Aurora A at equal Aurora A. FRY is
conserved over naive + primed + the two complexes apart from supply
and loss. PLK1 and Aurora A are returned intact.

Absorbed or unresolved: further phosphorylation of FRY by PLK1 and
by Aurora A has no assigned consequence and is not modeled. Spindle
pole localization, microtubule binding and other reported FRY
partners are not used. One priming event stands for the CDK1 sites.
FRY is absent from the hepatocyte abundance table read here, so the
standing amount is assumed. Rates are borrowed model scales from
l05_bora. Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_gravin import free as plk1
from runs.contributions.l05_bora import latent
from runs.contributions.l06_ireb2 import pair
from runs.contributions.l09_fbxl7 import client as aurka
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FurryScaffold(Component):
    source = (
        "PMID 22753416. No rate is converted from its assays. Borrowed "
        "from l05_bora: 1/(U² T) CDK1 priming at unit kinase and ATP, "
        "1/(U T) binding and 2 T residence for each partner. Assumed: "
        "ordered binding with PLK1 first, 1/(U T) transfer within the "
        "complex at unit ATP, and a 5 T priming mark under buffered "
        "phosphatases. One ATP per phosphate, one phosphate returned "
        "when the priming mark is removed."
    )
    cdk: Stock = reads_amount(U)
    naive: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    latent: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    ternary: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    priming = parameter(1 / (U * U * T), nonnegative=True)
    reset = parameter(0.2 / T, nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    prime = cycle(rate=priming * cdk * naive * atp,
                  per_cycle=[move(1, naive, primed), move(1, atp, adp)])
    unprime = cycle(rate=reset * primed, per_cycle=[move(1, primed, naive), form(1, pi)])
    dock = cycle(rate=binding * primed * latent,
                 per_cycle=[spend(1, primed), spend(1, latent), form(1, docked)])
    undock = cycle(rate=release * docked,
                   per_cycle=[spend(1, docked), form(1, primed), form(1, latent)])
    join = cycle(rate=binding * docked * kinase,
                 per_cycle=[spend(1, docked), spend(1, kinase), form(1, ternary)])
    leave = cycle(rate=release * ternary,
                  per_cycle=[spend(1, ternary), form(1, docked), form(1, kinase)])
    # Aurora A and the scaffold are retained; PLK1 leaves active.
    activate = cycle(rate=transfer * ternary * atp,
                     per_cycle=[spend(1, ternary), form(1, primed), form(1, kinase), form(1, active),
                                move(1, atp, adp)],
                     publish_extent=True)


naive, primed, docked, ternary = (
    cell.stock(cytosol, name, U) for name in (
        "free_fry", "fry_cdk1_primed", "fry_latent_plk1", "fry_latent_plk1_aurka",
    )
)
parts: tuple[Component, ...] = (
    FurryScaffold(cdk=pair, naive=naive, primed=primed, latent=latent, docked=docked,
                  kinase=aurka, ternary=ternary, active=plk1, atp=atp_c, adp=adp_c,
                  pi=phosphate_c).named("l05_fry_plk1_aurka_scaffold"),
    # Each of these has two draws: priming and loss, docking and reset,
    # release and Aurora A joining, release and transfer.
    Access(pool=naive).named("l05_free_fry_access"),
    Access(pool=primed).named("l05_fry_primed_access"),
    Access(pool=docked).named("l05_fry_latent_plk1_access"),
    Access(pool=ternary).named("l05_fry_ternary_access"),
    synthesis(naive, 0.02 * U / T, source=(
        "Assumed. No Translation exists. A small standing cytoplasmic "
        "supply, present in interphase and inert without CDK1."
    )),
    degradation(naive, 0.1 / T, source="Assume 10 T free lifetime, protected while primed or bound."),
)
# Free scaffold at its supply balance, 0.02 U/T over 0.1/T.
start: dict[Stock, Quantity] = {naive: 0.2 * U, primed: 0 * U, docked: 0 * U, ternary: 0 * U}
