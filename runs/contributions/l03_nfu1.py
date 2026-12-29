"""GP-Q9UMS0-0051604. NFU1 takes up a bridged [2Fe-2S] and hands it on.

PMID 27538573 (Cowan and colleagues 2016, human Nfu in vitro; abstract
read) characterizes the cluster chemistry of human NFU1: it takes up a
[2Fe-2S] cluster from the physiologically relevant glutathione-bound
[2Fe-2S](GS)4 complex, holo Nfu shows a dimer-tetramer equilibrium with
two protein per cluster, reflecting a bridging cluster, glutathione can
extract the bound cluster, and the cluster transfers to apo human
ferredoxins at relatively fast rates.

l03_lias already spends a loaded NFU1 carrier for each lipoyl
completion and leaves apo NFU1 behind, but nothing loaded it: the
carrier pool started empty with no source, so apo NFU1 only
accumulated. Here apo NFU1 takes one transferable [2Fe-2S] of
l01_niaufx, two chains per cluster, and the loaded carrier either
serves LIAS as before or donates its cluster to apo FDX1 and apo FDX2
of l03_cisd3, returning both chains.

Another component sees three things. Lipoyl synthesis can now run past
the first carrier, so the glycine cleavage and 2-oxoacid dehydrogenase
arms of l03_gldc keep their lipoyl supply. NFU1 loading competes with
NDUFV1, NDUFV2, NDUFS1, NDUFS7, NDUFS8, METTL17 and MOCS1 for the same
transferable clusters. And ferredoxin maturation gains a second donor
beside the MiNT route of l03_cisd3, so the loaded carrier is shared
between lipoyl synthesis and ferredoxin loading.

Glutathione extraction of the bound cluster is named and not
implemented: no matrix glutathione pool is read here, and adding one
fate without it would bias the carrier. The dimer-tetramer equilibrium
is absorbed into the 2:1 stoichiometry. Clusters are conserved: each
loading takes one transferable cluster and each donation places it on
one ferredoxin. Apo NFU1 starts empty in l03_lias, so the default cell
is unchanged. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_niaufx import small
from runs.contributions.l03_cisd3 import apo1, apo2
from runs.contributions.l03_lias import empty, loaded
from runs.contributions.l03_star import fdx1
from runs.contributions.l06_fdxr import oxidized
from runs.contributions.l09_turnover import Access


class NfuLoading(Component):
    source = (
        "Measured stoichiometry, PMID 27538573: two chains per bridging "
        "[2Fe-2S]. No rate in these units. Assumed 1/(U U T), the late "
        "ISC transfer scale of l01_niaufx, written second order in apo "
        "chain so that pairing limits loading as the cluster does. The "
        "donor here is the shared transferable cluster pool, which "
        "stands in for the glutathione-bound complex of that study."
    )
    apo: Stock = reads_amount(U)
    cluster: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    loading = parameter(1 / (U * U * T), nonnegative=True)
    load = cycle(rate=loading * apo * apo * cluster,
                 per_cycle=[spend(2, apo), spend(1, cluster), form(1, holo)],
                 publish_extent=True)


class FerredoxinDonation(Component):
    source = (
        "PMID 27538573 reports transfer to apo human ferredoxins at "
        "relatively fast rates, with no constant in these units. "
        "Borrow the 0.5/(U T) per-site transfer of the MiNT route in "
        "l03_cisd3, so NFU1 and MiNT donate at the same slope and "
        "differ only in supply. Both chains return as apo NFU1. FDX2 "
        "is counted as oxidized on receipt, as in that module."
    )
    holo: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    donate = cycle(rate=activity * holo * acceptor,
                   per_cycle=[spend(1, holo), form(2, apo), move(1, acceptor, product)],
                   publish_extent=True)


parts: tuple[Component, ...] = (
    NfuLoading(apo=empty, cluster=small, holo=loaded).named("l03b_nfu1_cluster_loading"),
    FerredoxinDonation(holo=loaded, apo=empty, acceptor=apo1,
                       product=fdx1).named("l03b_nfu1_fdx1_donation"),
    FerredoxinDonation(holo=loaded, apo=empty, acceptor=apo2,
                       product=oxidized).named("l03b_nfu1_fdx2_donation"),
    Access(pool=empty).named("l03b_apo_nfu1_access"),
)
# Apo and loaded NFU1, the transferable clusters and the apo ferredoxin
# cohorts keep their owners' policies in l03_lias, l01_niaufx and
# l03_cisd3. Illustrative: pulse apo NFU1 with clusters available and
# compare lipoyl completion with FDX1 and FDX2 loading.
start: dict[Stock, Quantity] = {}
