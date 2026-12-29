"""Q9NRH1 YAE1. With LTO1 it is the adapter that brings apo ABCE1 to
cytosolic iron-sulfur cluster insertion.

UniProt Q9NRH1: the LTO1:YAE1 complex is a target-specific adapter
that probably recruits apo-ABCE1 to the cytosolic iron-sulfur protein
assembly (CIA) machinery. PMID 26182403 (Paul et al., eLife 2015):
in yeast, Yae1-Lto1 binds apo Rli1 (ABCE1) and the CIA targeting
complex and is needed for iron incorporation into Rli1 and not into
other cytosolic Fe-S proteins; human YAE1 with LTO1 (ORAOV1)
replaces the yeast pair. PMID 23318452 is the second entry
reference. Barthelme et al., J Biol Chem 2007: the ABCE1 N-terminal
domain carries two [4Fe-4S] clusters.

Client: apo ABCE1. One free adapter holds one apo ABCE1. Two
deliverable [4Fe-4S] of l05_cdkal1, made by l03_cia_coupling, are
inserted, the adapter is released and reused, and the product is the
active ABCE1 of l06_abce1 that splits non-stop and vacant ribosomes.
Finite adapter limits how fast an apo cohort matures. Clusters used
here are lost to CDKAL1 loading and ACO1 maturation. With a CIAPIN1
message pulse and donors supplied, give an apo ABCE1 pulse, vary the
adapter and compare active ABCE1, non-stop rescue and CDKAL1
loading. ABCE1 is conserved over apo + held + active apart from
supply and loss. Two clusters per ABCE1, none returned. The adapter
is conserved over free + holding.

Kept separate from the owner's supply: l06_abce1 delivers active
ABCE1 directly at 0.05 U/T, which absorbs maturation at sufficient
adapter and clusters. The deliverable cluster pool is empty without
a CIAPIN1 message, so routing all ABCE1 through this step would
remove ABCE1 from the resting cell. The explicit apo supply is
therefore off by default. To study the dependency, move part of the
owner's rate to the apo supply here so synthesis keeps one owner.

Absorbed or unresolved: YAE1 and LTO1 are one preformed 1:1 adapter.
The CIAO1:CIAO2B:MMS19 targeting complex is not a stock and is
absorbed into the insertion rate (hepatocyte CIAO1 7.2e4 copies per
cell, PMID 35579278 EV2 Tab3 row 2710, is of record; YAE1, LTO1 and
ABCE1 are absent from that table). The half-loaded intermediate and
cluster loss from mature ABCE1 are not modeled. The nuclear pool
and any role in ribosome biogenesis beyond ABCE1 are not used.
Rates are assumed model scales. Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_cdkal1 import donor as clusters
from runs.contributions.l06_abce1 import active as abce1
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AdapterMaturation(Component):
    source = (
        "PMID 26182403 for the ordered adapter route, yeast with human "
        "complementation. Assume 1:1 capture at 1/(U T) with 2 T "
        "residence and insertion at 1/(U T) of deliverable clusters, "
        "linear in the dilute regime. Two [4Fe-4S] per ABCE1 "
        "(Barthelme et al. 2007). The adapter is released intact."
    )
    adapter: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    cluster: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    insertion = parameter(1 / (U * T), nonnegative=True)
    hold = cycle(rate=capture * adapter * apo,
                 per_cycle=[spend(1, adapter), spend(1, apo), form(1, held)])
    drop = cycle(rate=release * held,
                 per_cycle=[spend(1, held), form(1, adapter), form(1, apo)])
    insert = cycle(rate=insertion * held * cluster,
                   per_cycle=[spend(1, held), spend(2, cluster), form(1, adapter), form(1, mature)],
                   publish_extent=True)


adapter = cell.stock(cytosol, "free_yae1_lto1", U)
apo = cell.stock(cytosol, "apo_abce1", U)
held = cell.stock(cytosol, "yae1_lto1_apo_abce1", U)
parts: tuple[Component, ...] = (
    AdapterMaturation(adapter=adapter, apo=apo, held=held, cluster=clusters,
                      mature=abce1).named("l05_yae1_abce1_maturation"),
    # Capture and loss draw on the free adapter and on apo ABCE1; release and insertion on the held pair.
    Access(pool=adapter).named("l05_free_yae1_lto1_access"),
    Access(pool=apo).named("l05_apo_abce1_access"),
    Access(pool=held).named("l05_yae1_lto1_apo_abce1_access"),
    synthesis(adapter, 0.01 * U / T, source=(
        "Assumed. No Translation exists for YAE1 or LTO1. A standing "
        "0.1 U adapter, a tenth of the 1 U ABCE1 it serves in turn."
    )),
    degradation(adapter, 0.1 / T, source="Assume 10 T free lifetime, protected while holding a client."),
    synthesis(apo, 0 * U / T, source=(
        "Optional apo ABCE1 supply, off by default. The l06_abce1 "
        "supply of active ABCE1 absorbs maturation. Move rate from "
        "there to here to make maturation explicit."
    )),
    degradation(apo, 0.2 / T, source=(
        "Assume a 5 T lifetime for unmatured ABCE1, shorter than the "
        "20 T of the mature protein in l06_abce1."
    )),
)
# Free adapter at its supply balance, 0.01 U/T over 0.1/T.
start: dict[Stock, Quantity] = {adapter: 0.1 * U, apo: 0 * U, held: 0 * U}
