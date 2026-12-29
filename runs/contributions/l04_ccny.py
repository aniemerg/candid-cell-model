"""An AMPK-sensitive cyclin Y cohort competes for cytosolic ATP.

R03 CPX-379 Description supports AMPK regulation. Human protein and
cell experiments (PMC7042329) place cyclin Y phosphorylation upstream
of CDK16 recruitment. PMC4613515 reports CDK16-dependent phosphorylation
of cyclin Y at a second site in cell lysates. Treat that as a reaction
within the assembled complex, retaining both partners. Assume other
prerequisites including 14-3-3 association are met and transfer the
AMPK effect to the shared alpha1/beta1/gamma2 pool. The second mark
indicates engagement, without attributing autophagy to that mark.

Assume 1:1 binding despite unresolved roster multiplicities. Start with
a finite 0.2 U competent cyclin pulse and limiting 0.1 U free CDK16.
Track the first activation only. Release returns CDK16 and puts the
twice-phosphorylated cyclin outside the fresh substrate pool. Ignore
phosphatase recovery. Account for one ATP per mark. Synthetic rates give
1/T priming at initial AMPK and ATP, 1/T binding at initial CDK16, and
1/T subsequent transitions at unit ATP.

Q8ND76 14-3-3 step (untested). Shehata et al. 2015 (PMC4613515,
Biochem J; human cells and binding assays): cyclin Y phosphorylated
on Ser100 and Ser326 binds 14-3-3, and losing those sites loses both
14-3-3 and CDK16 binding and CDK16 activity. The cofactor that
decides activity is therefore a 14-3-3 dimer on primed cyclin Y. It
was assumed present. It is now a counted state between priming and
CDK16 assembly, drawn from the shared YWHAZ pool of l04_foxo3 (isoform
choice assumed, the assays were not isoform-resolved). The dimer stays
through the bound and marked states and returns with CDK16 when the
complex ends. Consumers of the product are unchanged: CCNY-bound CDK16
phosphorylates NSF in l09_cdk16. While held, that 14-3-3 is absent
from FOXO3 export and the other YWHAZ clients.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions import l10_ampk as ampk, l10_exchange as energy
from runs.contributions.l04_foxo3 import ywhaz
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CyclinYActivation(Component):
    source = (
        "CPX-379. Count an assembled kinase before and after phosphorylation of bound CCNY. "
        "PMC4613515 for the 14-3-3 requirement. No affinity is converted. Assumed: "
        "1/(U T) docking at unit 14-3-3 and 2 T residence, one dimer equivalent per "
        "cyclin Y, release of the dimer when CDK16 leaves."
    )
    upstream: Stock = reads_amount(U)
    cyclin: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    licensed: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    priming = parameter(2.5 / (U * U * T), nonnegative=True)
    binding = parameter(10 / (U * T), nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(kinase, capacity=ceiling * kinase, grant=proportional)
    prime = cycle(
        rate=priming * upstream * cyclin * atp,
        per_cycle=[spend(1, cyclin), spend(1, atp), form(1, primed), form(1, adp)],
    )
    docking = parameter(1 / (U * T), nonnegative=True)
    undocking = parameter(0.5 / T, nonnegative=True)
    dock = cycle(
        rate=docking * primed * adaptor,
        per_cycle=[move(1, primed, licensed), spend(1, adaptor)],
    )
    undock = cycle(
        rate=undocking * licensed,
        per_cycle=[move(1, licensed, primed), form(1, adaptor)],
    )
    # Only 14-3-3-bound primed cyclin Y takes CDK16.
    assemble = cycle(
        rate=binding * licensed * kinase,
        per_cycle=[spend(1, licensed), spend(1, kinase), form(1, bound)],
    )
    phosphorylate = cycle(
        rate=activity * bound * atp,
        per_cycle=[spend(1, bound), spend(1, atp), form(1, marked), form(1, adp)],
        publish_extent=True,
    )
    release = cycle(
        rate=turnover * marked,
        per_cycle=[spend(1, marked), form(1, kinase), form(1, released), form(1, adaptor)],
    )


cyclin = cell.stock(cytosol, "fresh_ccny", U)
primed = cell.stock(cytosol, "ampk_primed_ccny", U)
licensed = cell.stock(cytosol, "ampk_primed_ccny_ywhaz", U)
kinase = cell.stock(cytosol, "available_cdk16", U)
bound = cell.stock(cytosol, "ccny_cdk16", U)
marked = cell.stock(cytosol, "twice_marked_ccny_cdk16", U)
released = cell.stock(cytosol, "released_twice_marked_ccny", U)
activation = CyclinYActivation(
    upstream=ampk.active, cyclin=cyclin, primed=primed, adaptor=ywhaz, licensed=licensed,
    kinase=kinase, bound=bound,
    marked=marked, released=released, atp=energy.atp_c, adp=energy.adp_c,
)
parts: tuple[Component, ...] = (
    activation,
    synthesis(kinase, 0.01 * U / T, source="Assume replacement matching initial free CDK16 loss."),
    degradation(kinase, 0.1 / T, source="Assume slow turnover confined to free CDK16."),
)
start: dict[Stock, Quantity] = {
    cyclin: 0.2 * U, kinase: 0.1 * U, primed: 0 * U, licensed: 0 * U, bound: 0 * U,
    marked: 0 * U, released: 0 * U,
}
