"""Thr463 phosphorylation shifts Kid away from durable spindle binding.

PMID 12727876 identifies CDK1-cyclin B as the kinase. Represent the
additional spindle interaction as an occupied lattice equivalent in
mitosis. Assume a mitotic polymer pulse accessible after nuclear envelope
breakdown. Follow only stable occupancy, omitting motor steps and weak
contacts. Treat modified Kid as chromosome-available, without imposing
chromosome attachment or interpreting a force.

At fixed KIF22 compare polymer accessible to katanin at different
assembled CDK1 inputs. Count occupied once in polymer and in Kid.
One ATP phosphate retained per mobile phosphorylated Kid.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l06_ireb2 import pair
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class KidPartition(Component):
    source = (
        "OPM-P14635-Q14807. Model capture of unmarked Kid only, with "
        "1 T encounter at unit lattice and 2 T residence. Assume low "
        "kinase load, 1 T transfer at unit partners on mobile Kid and "
        "2/T mobile access. Short pulse before dephosphorylation."
    )
    cdk: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(free, capacity=limit * free, grant=proportional)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=capture * free * lattice,
                 per_cycle=[move(1, free, bound), spend(1, lattice)])
    leave = cycle(rate=release * bound, per_cycle=[move(1, bound, free), form(1, lattice)])
    write = cycle(rate=transfer * cdk * free * atp,
                  per_cycle=[move(1, free, marked), move(1, atp, adp)], publish_extent=True)


free = cell.stock(cytosol, "mitotic_kif22", U)
bound = cell.stock(cytosol, "spindle_bound_kif22", U)
marked = cell.stock(cytosol, "kif22_pthr463", U)
parts: tuple[Component, ...] = (
    KidPartition(cdk=pair, free=free, bound=bound, lattice=polymer,
                 marked=marked, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U, marked: 0 * U}
