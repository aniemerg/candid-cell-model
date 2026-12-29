"""Set aside, not loaded: l05_yae1 implements the same LTO1:YAE1 step on the same apo_abce1.

Q8WV07 LTO1. The client is apo-ABCE1. The LTO1:YAE1 adapter takes
it to cytosolic iron-sulfur assembly, and it leaves as holo-ABCE1,
the active splitting factor that l06_abce1 uses for ribosome rescue.

PMID 26182403 (Paul 2015, yeast genetics and biochemistry with the
human ORAOV1 and YAE1D1 pair complementing): the Yae1:Lto1 complex is
a target-specific adapter that recruits apo Rli1, the ABCE1
ortholog, to the cytosolic iron-sulfur targeting complex. Without
the adapter ABCE1 gets no cluster while other cytosolic iron-sulfur
proteins are unaffected. ABCE1 carries two [4Fe-4S] clusters.

At matched apo-ABCE1 and deliverable clusters vary the adapter and
compare active ABCE1, non-stop rescue, and the clusters left for
CDKAL1 and ACO1. A held unit is one adapter and one apo-ABCE1. Each
maturation spends two clusters from the shared deliverable pool,
releases the adapter and adds one active ABCE1.

Assumed: 1:1 capture at 1/(U T) with 2 T residence from the borrowed
contact class. The two insertions are collapsed into one step that
is linear in clusters at 1/(U T). CIAO1, MMS19 and CIAO2B have no
stock, so that coefficient absorbs the targeting complex. The
adapter binds the apo form only. Apo-ABCE1 and adapter inputs are
zero by default, so the ready-made active supply of l06_abce1 is
unchanged. For the split comparison set that supply to zero, since
the two are alternative sources of the same active protein.
Illustrative, not a prediction. Implemented and parse-checked only.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l05_cdkal1 import donor as clusters
from runs.contributions.l06_abce1 import active
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AdapterCapture(TransContact):
    source = (
        "PMID 26182403. One LTO1:YAE1 heterodimer per apo-ABCE1 is "
        "assumed. Borrowed 1/(U T) capture and 2 T residence."
    )


class ClusterInsertion(Component):
    source = (
        "PMID 26182403 adapter-dependent cluster delivery to "
        "ABCE1. Two [4Fe-4S] per ABCE1 is the known cofactor "
        "content. No rate is reported. Assumed 1/(U T), linear in "
        "the deliverable cluster pool, with the adapter released "
        "at completion and iron and sulfide conserved from pool to "
        "protein."
    )
    held: Stock = reads_amount(U)
    cluster: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    adapter: Stock = reads_amount(U)
    insertion = parameter(1 / (U * T), nonnegative=True)
    mature = cycle(rate=insertion * held * cluster,
                   per_cycle=[spend(1, held), spend(2, cluster), form(1, holo), form(1, adapter)],
                   publish_extent=True)


# Owned here: the adapter, apo-ABCE1 and the held pair. Active ABCE1 and
# the cluster pool keep their owners and policies (the l06_abce1 share on
# active ABCE1, the l05_cdkal1 share on clusters).
adapter, apo, held = states = tuple(cell.stock(cytosol, name, U) for name in (
    "lto1_yae1_adapter", "apo_abce1", "lto1_yae1_apo_abce1",
))
parts: tuple[Component, ...] = (
    AdapterCapture(receptor=adapter, sites=apo, occupied=held).named("l06_lto1_apo_abce1_capture"),
    ClusterInsertion(held=held, cluster=clusters, holo=active, adapter=adapter).named("l06_lto1_abce1_cluster_insertion"),
    *(Access(pool=s).named("l06_lto1_" + label + "_access") for s, label in (
        (adapter, "adapter"), (apo, "apo_abce1"), (held, "held"),
    )),
    synthesis(adapter, 0 * U / T, source="Optional LTO1:YAE1 input. No Translation makes either chain yet."),
    synthesis(apo, 0 * U / T, source="Optional apo-ABCE1 input for the split comparison."),
    degradation(adapter, 0.05 / T, source="Borrow the 20 T free ABCE1 lifetime."),
    degradation(apo, 0.05 / T, source="Borrow the 20 T free ABCE1 lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
