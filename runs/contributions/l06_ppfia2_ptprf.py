"""O75334 PPFIA2. Liprin-alpha2 clusters LAR without a claimed activity change.

PMID 9624153 (Serra-Pages et al. 1998, J Biol Chem): the C-terminal
region of alpha-liprins binds the LAR phosphatase domains, liprins
dimerize through their coiled coils, and liprin-alpha2 alters LAR
cellular localization and induces LAR clustering. That is a physical
relocation. The abstract reports no change in catalytic rate. Binding
through the membrane-distal D2 domain is from the earlier LIP.1 work as
recalled, not re-read.

Keep the two apart. One competent liprin-alpha2 (l02_r2sp mature) holds
one surface LAR (l02_ptprf lar) in a clustered state. What follows from
occupancy alone: the held liprin is unavailable to CASK and to KIF1A
vesicle capture, and the held LAR leaves the free pool, so it is not
counted by first-order surface loss, by liprin-alpha3 clustering
(l01_ppfia3) or as a free TRIO anchor (l12_trio_lar). That last exclusion
is a competition assumption for tail-binding partners, not an observed
effect.

Catalysis is carried separately: clustered LAR keeps the same INSR
phosphotyrosine removal as free LAR, scaled by one parameter that
defaults to no change. Lower it to test the occlusion limit that
l01_ppfia3 adopts for liprin-alpha3. Compare liganded INSR
phosphorylation, CASK-bound liprin and retained vesicles across liprin
supply at matched LAR. Every input starts empty outside the neuronal
or insulin-responsive pulses that supply them.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_ptprf import lar
from runs.contributions.l02_r2sp import mature
from runs.contributions.l06_insr import active, bound
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LiprinLarCluster(Component):
    source = (
        "PMID 9624153, interaction and clustering, no kinetics. Assumed: "
        "one liprin-alpha2 per LAR tail, 1/(U T) capture and 2 T "
        "residence as l01_ppfia3 uses for liprin-alpha3. Higher-order "
        "cluster size is not resolved. PMC6954185 (LAR D1D2 with "
        "liprin-alpha3 SAM domains) is the structural basis for one tail "
        "per liprin protomer and is borrowed across paralogs."
    )
    scaffold: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    cluster = cycle(rate=capture * scaffold * receptor,
                    per_cycle=[spend(1, scaffold), spend(1, receptor), form(1, held)],
                    publish_extent=True)
    disperse = cycle(rate=off * held,
                     per_cycle=[spend(1, held), form(1, scaffold), form(1, receptor)])


class ClusteredLarActivity(Component):
    source = (
        "No measured effect of liprin-alpha2 on LAR catalysis. Borrow "
        "the l02_ptprf rate of 1/(U T) for free LAR and keep it by "
        "default (retained = 1). The substrate choice is the same "
        "extrapolation l02_ptprf makes. The enzyme is read and retained. "
        "l02_ptprf owns the policy for phosphorylated INSR."
    )
    enzyme: Stock = reads_amount(U)
    phosphorylated: Stock = reads_amount(U)
    liganded: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    retained = parameter(1, within=(0, 1))
    remove = cycle(rate=retained * activity * enzyme * phosphorylated,
                   per_cycle=[move(1, phosphorylated, liganded), form(1, pi)],
                   publish_extent=True)


held = cell.stock(cytosol, "ppfia2_ptprf_cluster", U)
parts: tuple[Component, ...] = (
    LiprinLarCluster(scaffold=mature, receptor=lar, held=held).named("l06_ppfia2_ptprf_cluster"),
    ClusteredLarActivity(enzyme=held, phosphorylated=active, liganded=bound,
                         pi=phosphate_c).named("l06_ppfia2_clustered_lar_activity"),
)
# The held state counts once in liprin-alpha2 and once in LAR totals.
start: dict[Stock, Quantity] = {held: 0 * U}
