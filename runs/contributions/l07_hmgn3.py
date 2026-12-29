"""Competing HMGN3 isoforms and the PCAF-dependent increment in H3K14ac.

Q15651 GO:0031492 IEA 439987 supports nucleosome binding indirectly.
PMC3713072, Glyt1 chromatin and purified nucleosome assays, reports
stimulation of PCAF by HMGN3a but not 3b in vitro. Model that increment
only. No negative transcriptional role is inferred for 3b. Competition
for a finite binding site is an assumption informed by HMGN1/2 exchange
in living cells (PMC1084210). Equal binding rates isolate stimulation.

Four effective contacts represent one per H3 equivalent. Contacts are
separate from modification states. Compare additional 3b at fixed 3a,
PCAF and SAGA donor supply. PCAF also writes K9. Approximate dilute
substrates with no enzyme saturation, sharing donor and K14 access with
the existing writers. The optional isoform cohorts are conserved.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l07_pcaf, l07_saga, l07_tftc
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class NucleosomeContact(Component):
    source = "Q15651. Equal illustrative residence times of 2 T as for other readers."
    reader: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(
        rate=association * reader * free,
        per_cycle=[spend(1, reader), spend(1, free), form(1, bound)],
    )
    detach = cycle(
        rate=release * bound,
        per_cycle=[spend(1, bound), form(1, reader), form(1, free)],
    )


class FacilitatedK14(Component):
    source = "PMC3713072. Borrow TFTC scale at full 4 U HMGN3a occupancy."
    occupied: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    activity = parameter(0.075 / (U * U * U * T), nonnegative=True)
    write = cycle(
        rate=activity * enzyme * occupied * donor * acceptor,
        per_cycle=[spend(1, donor), spend(1, acceptor), form(1, product), form(1, coa)],
        publish_extent=True,
    )


free = cell.stock(nucleus, "available_hmgn_contacts", U)
a = cell.stock(nucleus, "free_hmgn3a", U)
b = cell.stock(nucleus, "free_hmgn3b", U)
bound_a = cell.stock(nucleus, "bound_hmgn3a", U)
bound_b = cell.stock(nucleus, "bound_hmgn3b", U)
start: dict[Stock, Quantity] = {free: 4 * U, a: 0 * U, b: 0 * U, bound_a: 0 * U, bound_b: 0 * U}
writer = FacilitatedK14(
    occupied=bound_a, enzyme=l07_pcaf.pcaf, donor=l07_saga.acetyl_coa,
    acceptor=l07_tftc.k14_free, product=l07_tftc.k14_ac, coa=l07_saga.coa,
)
parts: tuple[Component, ...] = (
    NucleosomeContact(reader=a, free=free, bound=bound_a).named("hmgn3a"),
    NucleosomeContact(reader=b, free=free, bound=bound_b).named("hmgn3b"),
    RemodelerAccess(pool=free).named("hmgn_contact_access"),
    RemodelerAccess(pool=l07_tftc.k14_free).named("k14_access"), writer,
)
