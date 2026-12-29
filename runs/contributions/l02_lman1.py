"""R-HSA-947991. PMID 15635097 supports conformation-dependent
capture of one exposed high-mannose signal on folded procathepsin Z.
Count that sentinel as Man9. Supply a selected ER cohort separately
from unclassified UGGT2 clients. One effective LMAN1 binding unit per
cargo. Buffer calcium and pH, assume release in ERGIC and subsequent
onward travel to Golgi. Do not export bound lectin with the client.

At fixed COPII input, limited ARF1 or COPI delays receptor recycling.
Count receptor through loaded, outbound and ERGIC states, then in
retrieval intermediates. Cargo instead enters the free ERGIC and
Golgi states. Do not scale hepatocyte totals to active carrier sites.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions import l11_copi as back, l11_copii as forward
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LectinShuttle(Component):
    source = (
        "Assume 1/(U T) ER encounter and 1 T ERGIC dissociation. "
        "Borrow COPII transit 0.8/T for onward delivery and COPI "
        "recognition 0.5/(U² T) at the shared ARF1 and coat pools."
    )
    receptor: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    golgi: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    transit = parameter(0.8 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(receptor, capacity=limit * receptor, grant=proportional)
    bind = cycle(rate=capture * receptor * cargo,
                 per_cycle=[move(1, cargo, bound), spend(1, receptor)], publish_extent=True)
    release = cycle(rate=off * arrived,
                    per_cycle=[move(1, arrived, released), form(1, empty)], publish_extent=True)
    deliver = flow(source=released, target=golgi, rate=transit * released, publish_total=True)


active, cargo, bound, loaded, outbound, arrived, empty, released, golgi, coated, inbound = states = tuple(
    cell.stock(cytosol, label, U) for label in (
        "er_free_lman1", "er_proctsz_m9", "er_lman1_proctsz", "copii_lman1_proctsz",
        "outbound_lman1_proctsz", "ergic_lman1_proctsz", "ergic_free_lman1",
        "ergic_proctsz_m9", "golgi_proctsz_m9", "copi_lman1", "inbound_lman1",
    )
)
parts: tuple[Component, ...] = (
    LectinShuttle(receptor=active, cargo=cargo, bound=bound, arrived=arrived,
                  empty=empty, released=released, golgi=golgi),
    forward.Budding(cargo=bound, capacity=forward.free, loaded=loaded,
                    outbound=outbound, arrived=arrived).named("lman1_export"),
    back.CopiRetrieval(arf=back.active, donor=empty, free=back.free, coated=coated,
                       inbound=inbound, destination=active,
                       recognition=0.5 / (U * U * T)).named("lman1_return"),
    synthesis(active, 0.05 * U / T, source="Assume insertion sustaining 1 U free ER sites."),
    degradation(active, 0.05 / T, source="Assume 20 T lifetime in ER, no hour conversion."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
start[active] = 1 * U
