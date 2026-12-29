"""Q99996. Redistribute gamma-tubulin templates to cis-Golgi.

PMC2683699 supports GM130-dependent AKAP450 recruitment and Golgi
microtubule nucleation. Use distinct interphase GM130 sites rather
than drawing mitotic TPX2-release sites. Assume one scaffold per
accessible gamma-TuRC, with additional recruiters implicit. Use
fourteen gamma-tubulin equivalents per ring as in l04_wbp11. Send
new alpha/beta polymer to the common lattice. Local direction and
motor choice remain unresolved. No PKA reaction inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l05_brsk1 import gamma, capture
from runs.contributions.l06_ift74 import soluble, polymer
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GolgiTemplates(Component):
    source = (
        "Assume unit scaffold and ring encounters, 2 T residence "
        "at each step. Use BRSK1 growth per recruited equivalent "
        "without requiring centrosomal phosphorylation."
    )
    mobile: Stock = reads_amount(U)
    anchor: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    gamma: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    dimers: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    recruit = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    dock = cycle(rate=binding * mobile * anchor, per_cycle=[move(1, mobile, docked), spend(1, anchor)])
    detach = cycle(rate=off * docked, per_cycle=[move(1, docked, mobile), form(1, anchor)])
    bind = cycle(rate=recruit * docked * gamma / 14,
                 per_cycle=[move(1, docked, loaded), spend(14, gamma)], publish_extent=True)
    leave = cycle(rate=off * loaded, per_cycle=[move(1, loaded, docked), form(14, gamma)])
    grow = flow(source=dimers, target=lattice, rate=capture.gain * 14 * loaded * dimers, publish_total=True)


mobile, anchor, docked, loaded = states = tuple(cell.stock(cytosol, name, U) for name in (
    "mobile_akap450", "cis_golgi_gm130", "golgi_gm130_akap450", "golgi_akap450_gammaturc",
))
# Mathieson PMID 29449567 hepatic AKAP9 30.422 and 32.267 h.
# Use gene mean at assumed 10 min/T for free scaffold only.
loss = 0.693147 / (31.3445 * 6 * T)
parts: tuple[Component, ...] = (
    Access(pool=mobile).named("akap450_access"),
    Access(pool=docked).named("golgi_akap450_access"),
    GolgiTemplates(mobile=mobile, anchor=anchor, docked=docked, gamma=gamma,
                   loaded=loaded, dimers=soluble, lattice=polymer),
    synthesis(mobile, 0 * U / T, source="Optional AKAP450 supply."),
    degradation(mobile, loss, source="Hepatocyte proxy for free interphase scaffold."),
)
# Compare centrosomal recruitment and IFT74 cargo loading as GM130
# varies. Count 14 gamma per loaded unit, one GM130 per docked or loaded.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
