"""Q8WWC4, PMID 27642048. Transfer mammalian MAIP1-dependent
EMRE precursor protection to the human inner membrane. Treat the
matrix-facing leader and IMS-accessible segment as parts of one
precursor. Select the MAIP1-supported cohort. Keep m-AAA removal
of unassembled mature EMRE in l03_smdt1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l03_smdt1 import free
from runs.contributions.l03_timm23_sort import mpp
from runs.contributions.l03_tom_transit import TomTransit, free as tom
from runs.contributions.l03_yme_nd import exposed
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EmreProtection(Component):
    source = (
        "Approximate early inner membrane engagement as fast after "
        "TOM. Assume one MAIP1 per chain through cleavage and one "
        "MPP per protected precursor, without specifying a direct "
        "MAIP1-MPP interface. Use unit capture and 1 T cleavage "
        "timescale from ATP5F1B. Buffer hydrolytic water."
    )
    factor: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    processing: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    leader: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    cleavage = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=association * factor * client,
                 per_cycle=[move(1, client, protected), spend(1, factor)])
    load = cycle(rate=association * protected * enzyme,
                 per_cycle=[move(1, protected, processing), spend(1, enzyme)])
    release = cycle(rate=cleavage * processing,
                    per_cycle=[move(1, processing, mature), form(1, leader), form(1, factor), form(1, enzyme)],
                    publish_extent=True)


message, engaged, cargo, outer = (
    cell.stock(cytosol, "smdt1_" + name, U) for name in ("mrna", "ribosomes", "precursor", "tom_bound")
)
factor, client, protected, processing, leader = (
    cell.stock(matrix, name, U) for name in (
        "free_maip1", "pre_emre", "maip1_pre_emre", "mpp_maip1_pre_emre", "released_emre_leader",
    )
)
disposal, initial = exposed("pre_emre", client)
parts: tuple[Component, ...] = (
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=cargo).named("translate_smdt1"),
    TomTransit(pore=tom, cargo=cargo, engaged=outer, delivered=client).named("smdt1_passage"),
    *disposal,
    EmreProtection(factor=factor, client=client, protected=protected, enzyme=mpp,
                   processing=processing, mature=free, leader=leader),
    Access(pool=factor).named("free_maip1_access"),
    synthesis(factor, 0.05 * U / T, source="Balance unit free MAIP1 delivery."),
    degradation(factor, 0.05 / T, source="Borrow HIGD2A 20 T free lifetime."),
)
# Compare YME1L1 occupancy and MCU assembly across MAIP1 supply.
# Leaders count mature chains including later m-AAA losses.
start: dict[Stock, Quantity] = {
    **initial, factor: 1 * U, message: 0 * U, engaged: 0 * U, cargo: 0 * U,
    outer: 0 * U, client: 0 * U, protected: 0 * U, processing: 0 * U, leader: 0 * U,
}
