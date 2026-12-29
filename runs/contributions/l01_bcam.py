"""P50895. Surface BCAM capture of nidogen-retained laminin-521.

PMID 15975931 supports alpha5 recognition. PMID 16546822 identifies
521 as alpha5-beta2-gamma1. Reuse the 221 beta2-gamma1 intermediate
and 523 alpha5. Restrict to 521, with one gamma1 nidogen site as in
PMID 7781764. Assume a preassembled competent BCAM contact unit
per matrix trimer. No receptor oligomerization inference.

Compare nidogen availability for 111 at fixed laminin inputs across
BCAM pulses. Each new trimer state retains one of each chain. Both
matrix states hold nidogen. Only occupied holds BCAM. Keep surface
receptor fixed during contact. Hepatocyte hours do not set T.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions import l11_copii as coat
from runs.contributions.l02_laminin523 import alpha, BetaTwoAccess
from runs.contributions.l12_laminin111 import nidogen
from runs.contributions.l12_laminin221 import dimer
from runs.contributions.l12_nidogen221 import NidogenRetention221
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MatrixRetention521(NidogenRetention221):
    source = "Borrow gamma1 recruitment from 221 at 1 T unit input and 10 T residence."


class BCAMContact(Component):
    source = (
        "Borrow 221 trimer completion, 111 contact capture and 2 T "
        "residence. Assume matrix release only after BCAM release. "
        "Allow three retained-site uses per T as for laminin-111."
    )
    chain: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    matrix: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    limit = parameter(3 / T, nonnegative=True)
    access = share(matrix, capacity=limit * matrix, grant=proportional)
    join = parameter(1 / (U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    complete = cycle(rate=join * chain * pair, per_cycle=[move(1, pair, trimer), spend(1, chain)])
    bind = cycle(rate=capture * matrix * receptor,
                 per_cycle=[move(1, matrix, occupied), spend(1, receptor)], publish_extent=True)
    leave = cycle(rate=release * occupied, per_cycle=[move(1, occupied, matrix), form(1, receptor)])


trimer, loaded, outbound, golgi, secreted, matrix, occupied = (
    cell.stock(cytosol, "laminin521_" + stage, U)
    for stage in ("er", "copii", "outbound", "golgi", "secreted", "nidogen", "nidogen_bcam")
)
bcam = cell.stock(cytosol, "surface_bcam_sets", U)
parts: tuple[Component, ...] = (
    BetaTwoAccess(available=alpha).named("lama5_access"),
    BetaTwoAccess(available=dimer).named("lamb2_lamc1_access"),
    coat.Budding(cargo=trimer, capacity=coat.free, loaded=loaded,
                 outbound=outbound, arrived=golgi).named("laminin521_export"),
    coat.SurfaceDelivery(arrived=golgi, exposed=secreted).named("laminin521_secretion"),
    MatrixRetention521(soluble=secreted, linker=nidogen, retained=matrix),
    BCAMContact(chain=alpha, pair=dimer, trimer=trimer, matrix=matrix, receptor=bcam, occupied=occupied),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (trimer, loaded, outbound, golgi, secreted, matrix, occupied, bcam)
}
