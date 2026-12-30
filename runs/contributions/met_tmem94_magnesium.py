"""TMEM94 can spend a cytosolic ATP to deliver magnesium to the ER.

Q12767, PMID 38513662. Human GO:0015444 and GO:0160176 support
P-type magnesium transport and cytosol-to-ER direction. The specific
intermediates, one Mg per ATP, binding order and release rates are
assumptions. Capture one exchangeable cytosolic Mg in a reversible
complex. The ATP step transfers phosphate onto the pump and returns
ADP to the cytosol. Dephosphorylation releases Mg to the lumen and
orthophosphate to cytosol, restoring the same pump. Track one Mg
in either intermediate and one phosphate on the occluded complex.
Assume the Mg already associated with usable ATP remains buffered.
Do not count a second free magnesium as a transported substrate.

Use the shared SLC41A1 pool. This can limit ADPGK loading at its
existing effective free-Mg source and compete with matrix delivery.
Free ER Mg is kept separate from that source. No luminal binding
or backflow is implied. Treat this as an initial uptake comparison
at fixed voltage without an identified counterion. Zero luminal
start denotes no assigned initial load.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l07_slc41a1 import mg_in
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MagnesiumPump(Component):
    source = (
        "Q12767. Assume 1/T escape, 0.5 U resting dissociation "
        "scale, 1 U ATP midpoint and 0.5 times the phosphorylation "
        "rate for luminal discharge."
    )
    enzyme: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    occluded: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    off = parameter(1 / T, nonnegative=True)
    midpoint = parameter(0.5 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    release = parameter(0.5 * 1 / T, nonnegative=True)
    bind = cycle(
        rate=off * enzyme * cyt / midpoint,
        per_cycle=[move(1, enzyme, loaded), spend(1, cyt)],
    )
    retreat = cycle(
        rate=off * loaded,
        per_cycle=[move(1, loaded, enzyme), form(1, cyt)],
    )
    phosphorylate = cycle(
        rate=turnover * loaded * atp / (1 * U + atp),
        per_cycle=[move(1, loaded, occluded), move(1, atp, adp)],
    )
    discharge = cycle(
        rate=release * occluded,
        per_cycle=[move(1, occluded, enzyme), form(1, lumen), form(1, pi)],
        publish_extent=True,
    )


free = cell.stock(cytosol, "er_active_tmem94", U)
bound = cell.stock(cytosol, "er_tmem94_magnesium", U)
occluded = cell.stock(cytosol, "er_phospho_tmem94_magnesium", U)
lumen = cell.stock(cytosol, "er_luminal_free_magnesium", U)
parts: tuple[Component, ...] = (
    MagnesiumPump(
        enzyme=free, cyt=mg_in, loaded=bound, occluded=occluded,
        lumen=lumen, atp=atp_c, adp=adp_c, pi=phosphate_c,
    ).named("met_tmem94_pump"),
    synthesis(free, 0 * U / T, source="Conditional active ER pump cohort."),
    degradation(free, 0.02 / T, source="Assume 50 T free-pump lifetime."),
    Access(pool=free, ceiling=4 / T).named("met_tmem94_access"),
    Access(pool=bound, ceiling=4 / T).named("met_tmem94_bound_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, bound, occluded, lumen)}
