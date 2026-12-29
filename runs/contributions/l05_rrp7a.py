"""PMID 33199730, human fibroblast localization and pre-rRNA processing,
HEK293T association. PMID 34516797 human SSU processome. Use
co-recruitment to the nucleolus without asserting direct contact.
Resolve one functional RRP7A and NOL6 allotment per incomplete set.
Assume incorporation precedes new 47S capture and subsequent recycling
retains both within the pooled processome.

Move a fraction of existing available sets to incomplete at start.
At matched NOL6 vary RRP7A and compare A1 cleavage and downstream
pre-40S release. Count a pair per completion even after processing.
Use closed partner pulses. Hepatocyte bulk amounts give neither
nucleolar fraction nor a conversion to U. Borrow 1 T association
at unit partners, 2 T residence and processome 2/(U T) capture."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.nuclear_inventory import cell, nucleus
from cellmodel import move
from runs.contributions.l05_processome import available
from runs.contributions.l09_turnover import Access


class NucleolarRecruitment(Component):
    source = __doc__
    nol6: Stock = reads_amount(U)
    rrp7a: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    partial: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    load = parameter(2 / (U * T), nonnegative=True)
    retain = cycle(rate=bind * nol6 * rrp7a,
                   per_cycle=[move(1, nol6, retained), spend(1, rrp7a)])
    detach = cycle(rate=release * retained,
                   per_cycle=[move(1, retained, nol6), form(1, rrp7a)])
    complete = cycle(rate=load * retained * partial,
                     per_cycle=[move(1, partial, available), spend(1, retained)],
                     publish_extent=True)


nol6 = cell.stock(nucleus, "mobile_nol6", U)
rrp7a = cell.stock(nucleus, "mobile_rrp7a", U)
retained = cell.stock(nucleus, "nucleolar_rrp7a_nol6", U)
partial = cell.stock(nucleus, "ssu_sets_lacking_rrp7a_nol6", U)
reaction = NucleolarRecruitment(
    nol6=nol6,
    rrp7a=rrp7a,
    retained=retained,
    partial=partial,
    available=available,
)
parts: tuple[Component, ...] = (reaction, Access(pool=retained).named("rrp7a_nol6_access"),)
start: dict[Stock, Quantity] = {
    nol6: 0 * U,
    rrp7a: 0 * U,
    retained: 0 * U,
    partial: 0 * U,
}
