"""Q9ULI3 HEG1. Its tail is the finite junctional anchor for KRIT1.

Gingras, Liu and Ginsberg 2012 (PMID 23007647, J Cell Biol; crystal
structure, calorimetry and endothelial cells): the C-terminal HEG1
cytoplasmic tail binds the KRIT1 FERM domain, Kd about 1.2 µM, and
that contact localizes KRIT1 to cell-cell junctions. PMID 26780829
places HEG1 at endothelial junctions and adds a separate Rasip1 site
on the tail, which is not resolved here because Rasip1 has no stock.

Limiting site: one KRIT1 FERM site per HEG1 tail. KRIT1 at junctions
cannot exceed the tails supplied. The CCM2 PTB domain reads KRIT1 NPxY
motifs outside the FERM contact, so anchored KRIT1 still takes the
CCM2-PDCD10 scaffold. l12_ccm lumped association with arrival at a
junction and had no anchor. Here arrival is the HEG1 step.

Recruitment draws on the one free cytosolic KRIT1 pool, so less is
left for the ICAP1 decoy pair of l12_krit1 (more ICAP1 for beta1
tails, less talin attachment), for the l12_ccm route and for the
microtubule lattice of l12_krit_tracks. Release returns it.

Optional endothelial cohort, empty by default. Compare beta1-talin
attachment and junctional scaffold at equal KRIT1 across HEG1 tails.
Junctional occupancy alone does not specify permeability.
Illustrative, untested.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_ccm import scaffold
from runs.contributions.l12_krit1 import krit
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TailAnchor(Component):
    source = (
        "Q9ULI3, PMID 23007647. Measured: HEG1 tail peptide to KRIT1 "
        "FERM Kd about 1.2 µM by calorimetry (figure entered from "
        "memory of that paper, check before reuse). Borrowed: the l12_krit1 "
        "scale of 5 µM per U with equal synthetic 1/(U T) on-rates, so "
        "the tail off-rate is 1.2/5 per T, and the l12_ccm CCM2 PTB "
        "off-rate 15.5/5 per T (PMC4317034) for the scaffold contact "
        "on anchored KRIT1. Assumed: the two contacts are independent. "
        "Cross-assay scaling to full-length proteins is illustrative."
    )
    tail: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    anchored: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    tail_off = parameter((1.2 / 5) / T, nonnegative=True)
    scaffold_off = parameter((15.5 / 5) / T, nonnegative=True)
    anchor = cycle(rate=capture * tail * mobile,
                   per_cycle=[move(1, tail, anchored), spend(1, mobile)], publish_extent=True)
    leave = cycle(rate=tail_off * anchored,
                  per_cycle=[move(1, anchored, tail), form(1, mobile)])
    load = cycle(rate=capture * anchored * scaffold,
                 per_cycle=[move(1, anchored, loaded), spend(1, scaffold)], publish_extent=True)
    unload = cycle(rate=scaffold_off * loaded,
                   per_cycle=[move(1, loaded, anchored), form(1, scaffold)])


heg1, anchored, loaded = states = tuple(
    cell.stock(cytosol, name, U) for name in
    ("junctional_heg1_tails", "heg1_krit1", "heg1_krit1_ccm2_pdcd10")
)
route = TailAnchor(
    tail=heg1, mobile=krit, anchored=anchored, scaffold=scaffold, loaded=loaded,
).named("l05b_heg1_krit1_anchor")
parts: tuple[Component, ...] = (
    route,
    synthesis(heg1, 0 * U / T, source="Optional endothelial HEG1 input. No Translation makes it."),
    degradation(heg1, 0.05 / T, source="Assumed 20 T lifetime of unoccupied tails."),
    Access(pool=heg1).named("l05b_heg1_tail_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
