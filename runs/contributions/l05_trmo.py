"""Q9BU70 RHEA:70027. PMID 25063302 Fig 6 identifies human
cytoplasmic Ser tRNA in HeLa cells and reconstitutes human TRMO
activity. Resolve a supplied cognate Ser cohort, distinct from the
existing Lys and initiator substrates. Draw TC-AMP through shared
KEOPS. Assume rapid SAM exchange with the nucleus and buffered H+.

Like NSUN2, assume 1/T transfer at unit enzyme and 4 U donor.
Permit both t6A and methylated t6A forms to enter the common SARS1
pool at 1/T. Count methyl groups by extent beyond handoff, without
assuming a charging advantage."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import flow, move, share, proportional
from runs.contributions import l05_keops as k
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l10_psph import free


class SerineTRMO(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    t6a: Stock = reads_amount(U)
    methylated: Stock = reads_amount(U)
    sam: Stock = reads_amount(U)
    sah: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    handoff = parameter(1 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(t6a, capacity=limit * t6a, grant=proportional)
    methylate = cycle(rate=activity * active * t6a * sam,
                      per_cycle=[move(1, t6a, methylated), move(1, sam, sah)],
                      publish_extent=True)
    direct = flow(source=t6a, target=free, rate=handoff * t6a)
    deliver = flow(source=methylated, target=free, rate=handoff * methylated, publish_total=True)


active = cell.stock(cytosol, "active_trmo", U)
bare = cell.stock(cytosol, "trmo_ser_a37", U)
t6a = cell.stock(cytosol, "trmo_ser_t6a", U)
methylated = cell.stock(cytosol, "trmo_ser_m6t6a", U)
reaction = SerineTRMO(
    active=active,
    t6a=t6a,
    methylated=methylated,
    sam=sam,
    sah=sah,
    free=free,
)
parts: tuple[Component, ...] = (reaction, 
    k.Transfer(active=k.active, donor=k.donor, substrate=bare,
               modified=t6a, released=k.released).named("ser_keops"),
    *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0.1 * U / T, source="Assume balanced supply at 1 U active enzyme."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 1 * U,
    bare: 0 * U,
    t6a: 0 * U,
    methylated: 0 * U,
}
