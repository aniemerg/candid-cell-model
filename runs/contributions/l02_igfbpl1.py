"""Q8WX77. IGFBPL1 carries released IGF1 and presents it to IGF1R.

PMID 29391597 (Guo 2018, mouse retinal ganglion cells): IGFBPL1
binds IGF-1, the pair triggers calcium signaling and mTOR
phosphorylation, IGF-1 needs IGFBPL1 to promote axon growth, and
blocking IGF-1 signaling removes the IGFBPL1 effect. Borrowed from
mouse. No affinity or rate in the abstract. The packet's reference
PMID 15845387 describes a different IGFBP-related gene and is not
used. The general IGFBP statement in the function lead allows both
inhibition and stimulation. Only the supported stimulating case is
modeled.

Partner recruited and released. A supplied extracellular IGFBPL1
cohort reversibly takes IGF1 from the released pool of l11_syt10,
where IGFBP2, IGFBP5, IGFBP7 and the receptor also draw. The loaded
carrier hands its IGF1 to a free surface IGF1R, forming the liganded
receptor of l06_igf1r, and returns empty. The second signaling step
is receptor activation and IRS1 marking there, followed by the
shared AKT and 4E-BP1 chain. Compare liganded and active IGF1R and
IRS1 marking at matched IGF1 release with and without IGFBPL1, in
the presence of a retaining carrier such as IGFBP2.

Assumed: presentation by handoff, with no ternary complex kept. The
calcium response is not represented. Supply is zero by default and
nothing happens without released IGF1. Implemented without execution.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_igf1r import bound as liganded, free as receptor
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_syt10 import released
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class IgfPresentation(Component):
    source = (
        "PMID 29391597. Assumed: the IGFBP5 1/(U T) encounter and 4 T "
        "residence for IGF1 capture, and handoff to the receptor at the "
        "1/(U T) direct binding scale of l06_igf1r. One IGF1 per "
        "carrier and per receptor. The carrier is retained."
    )
    carrier: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.25 / T, nonnegative=True)
    handoff = parameter(1 / (U * T), nonnegative=True)
    load = cycle(rate=capture * carrier * ligand,
                 per_cycle=[move(1, carrier, loaded), spend(1, ligand)], publish_extent=True)
    unload = cycle(rate=off * loaded,
                   per_cycle=[move(1, loaded, carrier), form(1, ligand)])
    present = cycle(rate=handoff * loaded * receptor,
                    per_cycle=[move(1, loaded, carrier), move(1, receptor, occupied)],
                    publish_extent=True)


carrier, loaded = states = tuple(cell.stock(cytosol, name, U) for name in (
    "outside_igfbpl1", "outside_igf1_igfbpl1",
))
parts: tuple[Component, ...] = (
    synthesis(carrier, 0 * U / T, source="Optional secreted IGFBPL1 cohort. Abundance not supplied."),
    degradation(carrier, 0.05 / T, source="Assume a 20 T extracellular lifetime for the empty carrier."),
    Access(pool=carrier).named("l02b_outside_igfbpl1_access"),
    Access(pool=loaded).named("l02b_loaded_igfbpl1_access"),
    IgfPresentation(carrier=carrier, ligand=released, loaded=loaded, receptor=receptor,
                    occupied=liganded).named("l02b_igfbpl1_presentation"),
)
# Add loaded to IGF1 totals and both states to carrier totals. Each
# presentation moves one IGF1 into the liganded receptor count.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
