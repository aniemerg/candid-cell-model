"""PKC frees nuclear HABP4 from RACK1 and sends it out to store ribosomes.

Q5JVS0 (Ki-1/57), PMID 14699138, human L540 lymphoma cells and purified
proteins: HABP4 and RACK1 form a stable complex in resting cells. Phorbol
ester activates PKC, which phosphorylates HABP4 near its C terminus (Thr354
and Thr375 in UniProt). The RACK1 contact is lost and HABP4 leaves the
nucleus. The biological use of this exit is not shown there.

l05_habp4 starts from free cytosolic HABP4, which holds eEF2 on idle 80S
ribosomes. Its supply was only an optional pulse. Give that pool a nuclear
source under the active nuclear PRKCA of l04_hur_prkca, which stands in for
the phorbol-sensitive isoforms. Thus a PKC pulse now lowers free ribosomes
and eEF2 for translation, while HuR draws on the same kinase.

PKC is absent by default, so the nuclear cohort then stays put. Compare
dormant ribosomes and translation starts across PRKCA pulses at equal total
HABP4. Count HABP4 in all nuclear and cytosolic states and in dormant 80S.
Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l04_hur_prkca import active as pkc
from runs.contributions.l05_habp4 import habp4 as cytosolic
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class RackRelease(Component):
    source = (
        "PMID 14699138 for the contact, the marks and the exit, no rates. "
        "Assume one RACK1 per HABP4, 1/(U T) binding and a 10 T residence "
        "for the stable resting complex. Borrow the 1/(U² T) PRKCA step "
        "on HuR in l04_hur_prkca, with both threonines filled in one event "
        "and equal access to free and RACK1-bound HABP4. RACK1 is returned "
        "intact. Nuclear ATP exchange is rapid."
    )
    kinase: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    rack1: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.1 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=binding * free * rack1, per_cycle=[move(1, free, paired), spend(1, rack1)])
    leave = cycle(rate=off * paired, per_cycle=[move(1, paired, free), form(1, rack1)])
    mark_paired = cycle(rate=activity * kinase * paired * atp,
                        per_cycle=[move(1, paired, marked), form(1, rack1), move(2, atp, adp)],
                        publish_extent=True)
    mark_free = cycle(rate=activity * kinase * free * atp,
                      per_cycle=[move(1, free, marked), move(2, atp, adp)], publish_extent=True)


class MarkedExit(Component):
    source = (
        "PMID 14699138 for the exit. The carrier is not named, so assume "
        "first-order export over 2 T. Whether marked HABP4 can hold a "
        "ribosome is unknown. Assume it first loses both phosphates over "
        "2 T, with the phosphatase buffered, and that unmarked cytosolic "
        "protein reenters the nucleus over 10 T."
    )
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    home: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    export = parameter(0.5 / T, nonnegative=True)
    reset = parameter(0.5 / T, nonnegative=True)
    reentry = parameter(0.1 / T, nonnegative=True)
    leave = flow(source=inside, target=outside, rate=export * inside, publish_total=True)
    clear = cycle(rate=reset * outside, per_cycle=[move(1, outside, ready), form(2, pi)],
                  publish_extent=True)
    return_home = flow(source=ready, target=home, rate=reentry * ready)


free, rack1, paired, marked = (
    cell.stock(nucleus, name, U)
    for name in ("habp4", "habp4_accessible_rack1", "habp4_rack1", "habp4_pt354_pt375")
)
outside = cell.stock(cytosol, "habp4_pt354_pt375", U)
# Cytosolic HABP4 keeps the policy and the only loss in l05_habp4.
parts: tuple[Component, ...] = (
    RackRelease(kinase=pkc, free=free, rack1=rack1, paired=paired, marked=marked,
                atp=atp_c, adp=adp_c).named("l09_habp4_rack1_release"),
    MarkedExit(inside=marked, outside=outside, ready=cytosolic, home=free,
               pi=phosphate_c).named("l09_habp4_marked_exit"),
    Access(pool=free).named("l09_nuclear_habp4_access"),
    Access(pool=paired).named("l09_habp4_rack1_access"),
)
# A closed cohort at the assumed binding balance, 0.2 x 0.2 = 0.1 x 0.4.
start: dict[Stock, Quantity] = {
    free: 0.2 * U, rack1: 0.2 * U, paired: 0.4 * U, marked: 0 * U, outside: 0 * U,
}
