"""Resolve an additional SNRPA-dependent finishing route for the SMN pulse.

The existing route retains its implicit finishing factors. Both routes
draw the same cytoplasmic particles. Count explicit SNRPA incorporated
by the completion extent, even after U1 binds a precursor transcript.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_smn import particle
from runs.contributions.l04_u1 import free_u1
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class U1Finishing(Component):
    source = (
        "P09012 row 145605 IDA. NCBI Gene 6626, U1A associates with U1 "
        "stem loop II. Nucleic Acids Res 24:4614 mammalian reconstitution. "
        "Pool import followed by nuclear capture into one completion, "
        "assuming one vacant U1A site and other factors sufficient. "
        "No claim of absolute U1A dependence. At 1 U nuclear protein "
        "match l01_smn transit of 1/T. Allow twice that total import "
        "throughput. Bound protein stays with the mature particle."
    )
    core: Stock = reads_amount(U)
    protein: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    cores = share(core, capacity=ceiling * core, grant=proportional)
    proteins = share(protein, capacity=ceiling * protein, grant=proportional)
    finish = cycle(
        rate=capture * core * protein,
        per_cycle=[move(1, core, assembled), spend(1, protein)], publish_extent=True,
    )


free = cell.stock(nucleus, "additional_free_snrpa", U)
finishing = U1Finishing(core=particle, protein=free, assembled=free_u1)
supply = synthesis(free, 0 * U / T, source="Explicit extra nuclear U1A pulse only.")
loss = degradation(free, 0.04 / T, source="Assume free lifetime 25 T as in the SMN pulse.")
parts: tuple[Component, ...] = (finishing, supply, loss)
start: dict[Stock, Quantity] = {free: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_snrpa = measured_lifetime("SNRPA", free)
parts = life_snrpa.renew(parts)
start.update(life_snrpa.start)
