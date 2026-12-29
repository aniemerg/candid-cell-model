"""O94827. PMID 29084947 mouse motoneurons and eLife 4:e05597
support PLEKHG5-dependent Rab26 exchange and synaptic vesicle
targeting to preautophagosomal structures. Extrapolate to a human
terminal pulse of eligible vesicle clusters on the cytosolic face.
Assume switch hydrolysis at handoff and sustained presentation
to ATG16L1. Compare LC3 use and lysosome delivery against generic
cargo. Count GTP and GDP separately on free and vesicle-bound Rab.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l09_phagophore as ph
from runs.contributions.l09_dennd3_ywha import RetainedExchange, gtp, gdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Rab26Exchange(RetainedExchange):
    source = (
        "Borrow DENND3 exchange at 1 T for unit GEF and GTP. "
        "Retain active PLEKHG5 and exchange one GDP for one GTP."
    )


class SynapticHandoff(Component):
    source = (
        "One Rab26-GTP site per vesicle cluster. Assume 1 T "
        "capture at unit input then 1 T effective hydrolysis "
        "with permissive GAP. Return GDP-bound Rab26. Use shared "
        "LC3 transfer, ESCRT closure and SNARE fusion costs."
    )
    active: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    cluster: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    selected: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    recruitment = parameter(1 / (U * T), nonnegative=True)
    hydrolysis = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=recruitment * active * cluster,
                    per_cycle=[move(1, cluster, held), spend(1, active)])
    commit = cycle(rate=hydrolysis * held,
                   per_cycle=[move(1, held, selected), form(1, inactive), form(1, pi)])


gef, idle, loaded, cluster, held, selected, rim, bound, closed, delivered = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "active_plekhg5", "rab26_gdp", "rab26_gtp", "synaptic_vesicle_cluster",
        "rab26_vesicle_cluster", "selected_synaptic_vesicles", "sv_lc3_rim",
        "sv_escrt_rim", "closed_sv_carrier", "delivered_sv_cluster",
    )
)
parts: tuple[Component, ...] = (
    Rab26Exchange(held=gef, before=idle, after=loaded, donor=gtp, displaced=gdp),
    SynapticHandoff(active=loaded, inactive=idle, cluster=cluster, held=held,
                    selected=selected, pi=ph.phosphate_c),
    ph.Expansion(catalyst=ph.active, cargo=selected, charged=ph.charged,
                 lipid=ph.lipid, closed=rim).named("rab26_expansion"),
    ph.Closure(rim=rim, free=ph.free, bound=bound, closed=closed, vps4=ph.enzyme,
               atp=ph.atp_c, adp=ph.adp_c, pi=ph.phosphate_c).named("rab26_closure"),
    ph.AutophagicDelivery(closed=closed, ready=ph.ready, cis=ph.cis, delivered=delivered,
                          outer=ph.outer, available=ph.lys.ready, spent=ph.lys.spent).named("rab26_fusion"),
    synthesis(gef, 0 * U / T, source="Optional terminal PLEKHG5 pulse."),
    degradation(gef, 0.1 / T, source="Borrow DENND3 10 T free lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
