"""Resolve inward movement of the exoplasmic fraction of incoming PC.

O43520 GO:0140345 IDA 45170–1. Human cell uptake of fluorescent PC
(PMID 25315773) supports inward transport despite the same paper's
opposite GO:0090554 annotation at row 45159. Model inward transport
only, extrapolating the analogue result to one eligible native pool.
Represent a surface-competent ATP8B1 complex including its partner.
Assume one ATP per productive flip. No reverse or passive flux here.

Borrow 0.5/T Golgi delivery from l12_smpd3 and assume 2/T mobilization
to allow concurrent SGMS1 activity on the same Golgi PC. Track the
lumen-facing cargo fraction alone, preserving orientation at fusion.
Compare active 0.1 vs 1 U at matched Golgi input. Outer plus inner PC
equals cumulative delivery from zero. Each inner gain adds one ADP and
phosphate while competing for shared ATP.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_osbp import pc
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SurfacePC(Component):
    source = (
        "O43520. Lump vesicle transit and fusion. Assume low occupancy "
        "and 1 T mean outer residence at unit ATP and active complex. "
        "Water and Mg buffered. Membrane addresses encoded by stock."
    )
    golgi: Stock = reads_amount(U)
    outer: Stock = reads_amount(U)
    inner: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transit = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(golgi, capacity=ceiling * golgi, grant=proportional)
    deliver = flow(source=golgi, target=outer, rate=transit * golgi, publish_total=True)
    flip = cycle(
        rate=activity * active * atp * outer,
        per_cycle=[move(1, outer, inner), move(1, atp, adp), form(1, pi)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "surface_active_atp8b1", U)
outer = cell.stock(cytosol, "outer_surface_pc", U)
inner = cell.stock(cytosol, "inner_surface_pc", U)
transport = SurfacePC(golgi=pc, outer=outer, inner=inner, active=active,
                      atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (
    transport,
    synthesis(active, 0.1 * U / T, source="Effective ATP8B1 assembly and delivery for 1 U reference."),
    degradation(active, 0.1 / T, source="Assume surface loss slower than vesicle arrival, mean 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, outer: 0 * U, inner: 0 * U}
