"""RC-198772. Apo cytochrome b5 takes a heme and becomes the NDOR1 acceptor.

Reactome R-HSA-198772, in vitamin C metabolism, is CYB5A P00167 with its
ferriheme (ChEBI:55376), citing PMIDs 17222174 and 7668255; the record
was read from the queue and neither paper was. The curated state is the
holoprotein: the apoprotein with no heme is not that acceptor.

l06_ndor1 already offers an oxidized soluble b5 pool as an optional
one-electron acceptor for the dual flavin reductase, beside the CIAPIN1
route, but nothing made it: the pool started empty with no supply, so
heme could not limit it. Cytosolic heme b is in l03_gower, read by
globin assembly and the heme-regulated kinase of l01_hri, and
l03_flvcr1 now fills it from the matrix.

Here apo CYB5A takes one heme from that pool and joins the oxidized b5
pool, so the acceptor is made from the cell's own heme.

Another component sees heme supply reach this electron route. New heme
that FLVCR1-2 exports can end up on b5 rather than on globin or
quietening HRI, and once there it gives NDOR1 something to reduce,
which draws cytosolic NADPH through that enzyme. With heme short, apo
protein accumulates and the b5 route stays closed while the CIAPIN1
route continues.

The apo cohort starts empty with no supply of its own, and the heme
pool rests at zero until FLVCR1-2 or another source fills it, so the
default cell is unchanged. Loading is written as irreversible and
complete, with no axial ligand chemistry, no membrane anchoring and no
distinction between the soluble and the outer-membrane forms, which
the Reactome record places at the outer membrane. Heme is conserved:
one per holoprotein, retained until the protein retires with it.
Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l03_gower import heme
from runs.contributions.l06_ndor1 import b5
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HemeLoading(Component):
    source = (
        "R-HSA-198772 for the holoprotein state; no rate is given "
        "there. Assumed one heme per chain and 1/(U T) loading at unit "
        "apoprotein and unit heme, the association scale used for the "
        "other cofactor loadings in this cell. Irreversible on this "
        "timescale, with no ligand exchange."
    )
    apo: Stock = reads_amount(U)
    heme: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    load = cycle(rate=loading * apo * heme,
                 per_cycle=[move(1, apo, holo), spend(1, heme)], publish_extent=True)


apo = cell.stock(cytosol, "apo_cyb5a", U)
parts: tuple[Component, ...] = (
    HemeLoading(apo=apo, heme=heme, holo=b5).named("l03b_cyb5a_heme_loading"),
    Access(pool=apo).named("l03b_apo_cyb5a_access"),
    synthesis(apo, 0 * U / T, source="Optional apo CYB5A cohort; the b5 pool itself has no other supply."),
    degradation(apo, 0.05 / T, source="Assumed 20 T lifetime for the unloaded chain, the scale used for other apo cohorts here."),
)
# Cytosolic heme keeps its policy with its owner in l03_gower and the
# oxidized b5 pool its declaration and start in l06_ndor1. Illustrative:
# supply apo CYB5A with FLVCR1-2 exporting heme and compare NDOR1
# turnover, globin assembly and HRI activity.
start: dict[Stock, Quantity] = {apo: 0 * U}
