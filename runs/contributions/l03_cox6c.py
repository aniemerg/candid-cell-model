"""P09669, P10176, P10606, P24311 (PMIDs 23122588 and 30030519). PMC10398661 human complex IV assembly modules.
Resolve COX5B, COX6C, COX7B and COX8A within the MT-CO2 module before recruitment to
S3 with or without TIMM13. Choose copper loading before their
association for accounting. The molecular order is uncertain.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l03_timm23_sort import cua_loaded, competent
from runs.contributions.l03_tfam_import import matrix_delivery
from runs.contributions.l03_tom_transit import TomTransit, free
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell


class Cox6cJoining(Component):
    source = (
        "Assume rapid sorting after TOM transit. Use one each of COX5B, COX6C, COX7B and COX8A "
        "per oxidase monomer with the unit assembly slope of "
        "l03_timm23_sort and negligible loss during assembly."
    )
    subunit: Stock = reads_amount(U)
    seventh: Stock = reads_amount(U)
    fifth: Stock = reads_amount(U)
    eighth: Stock = reads_amount(U)
    copper_loaded: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    # Saturate the matrix-side encounter at 1 U, retaining
    # previous joining scale at one U COX5B. No stable subcomplex inferred.
    _available = 2 * fifth / (1 * U + fifth)
    # Same assumed 1 U midpoint for COX7B. Total hepatocyte copies
    # (Niu PMID 35579278) do not constrain free inserted COX7B.
    _seventh = 2 * seventh / (1 * U + seventh)
    join = cycle(rate=association * subunit * eighth * copper_loaded * _available * _seventh,
                 per_cycle=[move(1, copper_loaded, complete), spend(1, subunit), spend(1, eighth), spend(1, fifth),
                            spend(1, seventh)],
                 publish_extent=True)


message, engaged, precursor, held = (
    cell.stock(cytosol, "cox6c_" + name, U) for name in ("mrna", "ribosomes", "precursor", "tom_bound")
)
inserted = cell.stock(matrix, "inserted_cox6c", U)
message7, engaged7, precursor7, held7 = (
    cell.stock(cytosol, "cox7b_" + name, U) for name in ("mrna", "ribosomes", "precursor", "tom_bound")
)
inserted7 = cell.stock(matrix, "inserted_cox7b", U)
# Membrane subunits compete for the same TOM entry capacity.
message8, engaged8, precursor8, held8 = (
    cell.stock(cytosol, "cox8a_" + name, U) for name in ("mrna", "ribosomes", "precursor", "tom_bound")
)
inserted8 = cell.stock(matrix, "inserted_cox8a", U)
message5, engaged5, precursor5 = (
    cell.stock(cytosol, "cox5b_" + name, U) for name in ("mrna", "ribosomes", "precursor")
)
# Matrix-peripheral subunit. Assume TIM23/PAM and MPP as for TFAM.
mature5 = cell.stock(matrix, "matrix_cox5b", U)
delivery5, initial5 = matrix_delivery("cox5b", precursor5, mature5)
parts: tuple[Component, ...] = (
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=precursor).named("translate_cox6c"),
    TomTransit(pore=free, cargo=precursor, engaged=held, delivered=inserted).named("cox6c_passage"),
    tr.Translation(message=message8, free=tr.free, engaged=engaged8, product=precursor8).named("translate_cox8a"),
    TomTransit(pore=free, cargo=precursor8, engaged=held8, delivered=inserted8).named("cox8a_passage"),
    tr.Translation(message=message5, free=tr.free, engaged=engaged5, product=precursor5).named("translate_cox5b"),
    *delivery5,
    tr.Translation(message=message7, free=tr.free, engaged=engaged7, product=precursor7).named("translate_cox7b"),
    TomTransit(pore=free, cargo=precursor7, engaged=held7, delivered=inserted7).named("cox7b_passage"),
    Cox6cJoining(seventh=inserted7, subunit=inserted, fifth=mature5, eighth=inserted8, copper_loaded=cua_loaded, complete=competent),
)
# Compare S3 output at fixed copper. Each retained CuA before or
# after joining holds two copper equivalents. Keep basal IV separate.
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, engaged, precursor, held, inserted)}
start.update({s: 0 * U for s in (message8, engaged8, precursor8, held8, inserted8)})
start.update(initial5)
start.update({s: 0 * U for s in (message5, engaged5, precursor5, mature5)})
# Limiting COX7B retains CuA in the unjoined pool. Count one
# imported chain in inserted7 or per completed join.
start.update({s: 0 * U for s in (message7, engaged7, precursor7, held7, inserted7)})
