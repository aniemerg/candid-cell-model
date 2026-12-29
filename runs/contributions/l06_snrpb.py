"""Two RNA-loaded Sm subcores compete for a finite SmB-D3 pulse.

Compare increasing U2 subcore at fixed U1 subcore and dimer. Follow new
free U1 into ACTB recognition and U2 into U2AF recruitment. Count free
dimer plus both completion extents, and each subcore plus its own extent.
Use independent preloaded RNA inputs, excluding the SmD1 cohort already
committed to U1 in l04_prmt5 and the initial mature nuclear particles.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l04_u1 import free_u1
from runs.contributions.l04_u2af import free_u2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SmRingClosure(Component):
    source = (
        "P14678 GO:1990446 and GO:1990447. Kambach et al PMID 10025403 "
        "D3B dimer structure and shared Sm ring. Assume one SmB or B-prime "
        "in each available dimer, remaining five Sm proteins on each RNA. "
        "Lump SMN handoff, maturation and import into irreversible capture "
        "at equal assumed 1/(U T). No renewal during the assembly pulse."
    )
    dimer: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    u1: Stock = reads_amount(U)
    u2: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    finish_u1 = cycle(rate=capture * dimer * first,
                      per_cycle=[spend(1, dimer), spend(1, first), form(1, u1)],
                      publish_extent=True)
    finish_u2 = cycle(rate=capture * dimer * second,
                      per_cycle=[spend(1, dimer), spend(1, second), form(1, u2)],
                      publish_extent=True)


dimer = cell.stock(cytosol, "snrpb_snrpd3", U)
first = cell.stock(cytosol, "u1_sm_subcore", U)
second = cell.stock(cytosol, "u2_sm_subcore", U)
parts: tuple[Component, ...] = (
    SmRingClosure(dimer=dimer, first=first, second=second, u1=free_u1, u2=free_u2),
)
# Each pulse equals a tenth of its starting mature cohort, dimers cover half.
start: dict[Stock, Quantity] = {dimer: 0.1 * U, first: 0.1 * U, second: 0.1 * U}
