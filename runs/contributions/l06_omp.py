"""P47874 (OMP, olfactory marker protein; not orotidine phosphate).
At matched cAMP production vary OMP and compare free cAMP, calcium
entry through the olfactory CNG channel (l11_cnga4), and the cAMP
left for the phosphodiesterases, EPAC2 and the other cAMP readers.
OMP holds one cAMP and returns it unchanged, so it delays and lowers
the free peak without consuming any. Each held unit is one OMP and
one cAMP, counted in both totals.

The physical step toward synaptic transmission is this capture: free
cAMP gates the ciliary channel whose depolarization drives firing.
Firing and transmitter release are not modeled, and the CaM adaptation
of the channel that buffering is reported to avoid is not resolved, so
only the first-order effect on free cAMP and channel gating appears.
OMP partners reported elsewhere (BEX proteins, sodium-calcium
exchange) are left out, not set to zero.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l06_adrb1 import camp
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CyclicAmpBuffer(TransContact):
    source = (
        "PMID 32366818 (Nakashima 2020, mouse olfactory receptor "
        "neurons and OMP-null mice) OMP directly captures cAMP, "
        "swiftly lowers freely available cAMP after a stimulus and "
        "transiently uncouples CNG channel activity. No rate is "
        "taken from it. Assumed: one cAMP per OMP, 1/(U T) capture "
        "and 2 T residence from the borrowed contact class, a 0.5 U "
        "midpoint on the 1 micromolar per U cAMP scale this cell "
        "uses for PDE4C and the olfactory channel. Replace with the "
        "paper's measured affinity when re-read. Bulk cAMP stands "
        "for the ciliary pool, as in l11_cnga4."
    )


# Owned here: free OMP and its cAMP-holding form. cAMP keeps its owner
# (l06_adrb1) and its one policy (the bulk share in l01_pde4c).
free = cell.stock(cytosol, "free_olfactory_marker_protein", U)
held = cell.stock(cytosol, "olfactory_marker_protein_camp", U)
parts: tuple[Component, ...] = (
    CyclicAmpBuffer(receptor=free, sites=camp, occupied=held).named("l06_omp_camp_buffer"),
    Access(pool=free).named("l06_omp_free_access"),
    synthesis(free, 0 * U / T, source="Optional OMP supply. No Translation makes it yet."),
    degradation(free, 0.05 / T, source="Assume 20 T free lifetime. Held form protected."),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
