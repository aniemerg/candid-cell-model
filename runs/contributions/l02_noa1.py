"""Matrix RNA folding during small subunit maturation.

Q8NC60 rows 550795 (IDA, RNA folding, URS000044DFF6_9606) and
550800 (IDA, mtSSU assembly). Human cryo-EM state N1, PDB 9H52,
places NOA1 and METTL17 on the same particle. Assume a subset of
particles needs both. The ordering of binding and release is a modeling
choice. Other N1 factors and guanine nucleotide cycling are implicit.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions import l03_mettl17 as mt
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class NoaFolding(Component):
    source = (
        "PDB 9H52. One active NOA1 and one holo-METTL17 equivalent per "
        "joint particle. After NOA1 departure the existing METTL17 step "
        "retains the particle. Borrow l03_mettl17 time scale (1 T at unit "
        "amounts) and assume proportional access to free METTL17."
    )
    factor: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    joint: Stock = reads_amount(U)
    downstream: Stock = reads_amount(U)
    ceiling = parameter(4 * U / T, nonnegative=True)
    allocation = share(partner, capacity=ceiling, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    pair = parameter(1 / (U * T), nonnegative=True)
    completion = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * factor * client,
                 per_cycle=[spend(1, factor), spend(1, client), form(1, bound)])
    recruit = cycle(rate=pair * partner * bound,
                    per_cycle=[spend(1, bound), spend(1, partner), form(1, joint)])
    leave = cycle(rate=completion * joint,
                  per_cycle=[spend(1, joint), form(1, factor), form(1, downstream)],
                  publish_extent=True)


noa = cell.stock(matrix, "active_noa1", U)
client = cell.stock(matrix, "immature_noa1_client", U)
bound = cell.stock(matrix, "noa1_particle", U)
joint = cell.stock(matrix, "noa1_mettl17_particle", U)
folding = NoaFolding(factor=noa, client=client, bound=bound, partner=mt.factor,
                     joint=joint, downstream=mt.bound)
supply = synthesis(noa, 0.025 * U / T, source="Assume balanced import at 0.25 U free NOA1.")
loss = degradation(noa, 0.1 / T, source="Borrow l06_mterf4 free protein lifetime of 10 T.")
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (folding, supply, loss,
    SharedDraw(pool=noa).named("mitochondrial_matrix_active_noa1_shared_draw"))
# Match the illustrative METTL17 capacity. No extra particles until supplied.
start: dict[Stock, Quantity] = {noa: 0.25 * U, client: 0 * U, bound: 0 * U, joint: 0 * U}
