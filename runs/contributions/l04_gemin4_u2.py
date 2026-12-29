"""PMID 10725331 supports Gemin4 contacts with Sm proteins including
SmB. PMID 18984161 and doi:10.1038/s41467-023-42324-0 support SMN
transfer and opening of compact RNA. Model sequential availability
rather than imposing a stable Gemin4:SmB complex. Use pICln-derived
five-Sm SMN slots as an alternative to the full Sm allotment in DDX20.

After opening, one U2 subcore requires SmB:D3 from the existing pool.
Compare limited SmB:D3 with increasing Gemin4 for residual U2 subcore
and competing U1 and U7 closure. Count one RNA and five Sm proteins
through subcore delivery. Return Gemin5 and SMN and charge one ATP
only on the route that actually accepts that RNA.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions import l04_ddx20 as opening, l04_picln_6s as transfer, l06_snrpb as closure
from runs.contributions.l09_turnover import Access


class PartialU2Loading(Component):
    source = "Assume the original Gemin3/4 opening hazard of 1/T at unit inputs for the partial set."
    enzyme: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    presented: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * U * T), nonnegative=True)
    accept = cycle(rate=activity * enzyme * loaded * presented * atp,
                   per_cycle=[move(1, loaded, free), move(1, presented, waiting), form(1, carrier),
                              move(1, atp, adp), form(1, pi)], publish_extent=True)


parts: tuple[Component, ...] = (
    Access(pool=opening.presented).named("gemin5_pre_u2_access"),
    Access(pool=transfer.loaded).named("picln_five_sm_access"),
    PartialU2Loading(enzyme=opening.paired, loaded=transfer.loaded, free=opening.assembly.smn,
                     presented=opening.presented, carrier=opening.gemin5, waiting=closure.second,
                     atp=opening.energy.atp_c, adp=opening.energy.adp_c, pi=opening.ions.phosphate_c),
)
start: dict[Stock, Quantity] = {}
