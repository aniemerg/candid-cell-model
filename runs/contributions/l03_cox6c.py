"""P09669, P10176, P10606, P24311, P15954 (PMIDs 23122588 and 30030519). PMC10398661 human complex IV assembly modules.
Resolve COX5B, COX6C, COX7B, COX7C and COX8A within the MT-CO2 module before recruitment to
S3 with or without TIMM13. Choose copper loading before their
association for accounting. The molecular order is uncertain.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l03_timm23_sort import cua_loaded, competent
from runs.contributions.l03_tfam_import import matrix_delivery
from runs.contributions.l03_tom_transit import TomTransit, free
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell


class Cox6cJoining(Component):
    source = (
        "Assume rapid sorting after TOM transit. Use one each of COX5B, COX6C, COX7B, COX7C and COX8A "
        "per oxidase monomer with the unit assembly slope of "
        "l03_timm23_sort and negligible loss during assembly."
    )
    subunit: Stock = reads_amount(U)
    seventh_c: Stock = reads_amount(U)
    seventh: Stock = reads_amount(U)
    fifth: Stock = reads_amount(U)
    eighth: Stock = reads_amount(U)
    copper_loaded: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    # Approximate independent recruitment with an unknown order
    # by saturable availability for each imported partner. Approximate
    # the previous 1/T at five unit inputs. Cap at 2/T per
    # CuA-loaded chain by using the mean reciprocal availability
    # over possible bottlenecks, regularized at zero.
    turnover = parameter(2 / T, nonnegative=True)
    _all = subunit * eighth * fifth * seventh * seventh_c
    _four = (subunit * eighth * fifth * (seventh + seventh_c)
             + seventh * seventh_c * (subunit * eighth + subunit * fifth + eighth * fifth))
    _weight = _all / (_all + 0.2 * U * _four + 0.000001 * U * U * U * U * U)
    join = cycle(rate=turnover * copper_loaded * _weight,
                 per_cycle=[move(1, copper_loaded, complete), spend(1, subunit), spend(1, eighth), spend(1, fifth),
                            spend(1, seventh), spend(1, seventh_c)],
                 publish_extent=True)


message, engaged, precursor, held = (
    cell.stock(cytosol, "cox6c_" + name, U) for name in ("mrna", "ribosomes", "precursor", "tom_bound")
)
inserted = cell.stock(matrix, "inserted_cox6c", U)
message7, engaged7, precursor7, held7 = (
    cell.stock(cytosol, "cox7b_" + name, U) for name in ("mrna", "ribosomes", "precursor", "tom_bound")
)
inserted7 = cell.stock(matrix, "inserted_cox7b", U)
message7c, engaged7c, precursor7c, held7c = (
    cell.stock(cytosol, "cox7c_" + name, U) for name in ("mrna", "ribosomes", "precursor", "tom_bound")
)
inserted7c = cell.stock(matrix, "inserted_cox7c", U)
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
    # The waiting COX8A precursor is drawn by TOM capture and by SIFI in
    # l03_cox8a_sifi.
    Access(pool=precursor8).named("cox8a_precursor_access"),
    tr.Translation(message=message5, free=tr.free, engaged=engaged5, product=precursor5).named("translate_cox5b"),
    *delivery5,
    tr.Translation(message=message7, free=tr.free, engaged=engaged7, product=precursor7).named("translate_cox7b"),
    TomTransit(pore=free, cargo=precursor7, engaged=held7, delivered=inserted7).named("cox7b_passage"),
    tr.Translation(message=message7c, free=tr.free, engaged=engaged7c, product=precursor7c).named("translate_cox7c"),
    TomTransit(pore=free, cargo=precursor7c, engaged=held7c, delivered=inserted7c).named("cox7c_passage"),
    Cox6cJoining(seventh_c=inserted7c, seventh=inserted7, subunit=inserted, fifth=mature5, eighth=inserted8, copper_loaded=cua_loaded, complete=competent),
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
start.update({s: 0 * U for s in (message7c, engaged7c, precursor7c, held7c, inserted7c)})
