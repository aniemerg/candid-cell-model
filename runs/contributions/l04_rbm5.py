"""PMID 41994107. Human precatalytic spliceosome structures
support RBM5 occupancy on SF3B1 blocking tri-snRNP docking and
recruitment of DHX15. Restrict this pulse to a responsive branch
site. Assume U2 recognition on a primed substrate with ancillary
factors permissive. Follow the rejected RNA to release, without
predicting a later splice choice or assigning ACTB a target site.

Compare 0 and 1 U RBM5 at equal precursor for U2 available to ACTB
and DHX15 available to ILS. Count one U2 in every occupied state,
one RBM5 in arrested and loaded, one DHX15 in loaded. One RNA
persists until either dissociation or release for reconsideration.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_ils as late, l04_u2af as early, l10_exchange as energy
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus


class BranchRejection(Component):
    source = (
        "Assume stable arrest until unwinding. Borrow ILS 0.5 T unit "
        "capture and processing. One ATP per release is a lower bound, "
        "with rapid nucleotide exchange and implicit water."
    )
    recognized: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    arrested: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(2 / (U * T), nonnegative=True)
    activity = parameter(2 / (U * T), nonnegative=True)
    arrest = cycle(rate=capture * recognized * factor,
                   per_cycle=[move(1, recognized, arrested), spend(1, factor)])
    recruit = cycle(rate=capture * arrested * enzyme,
                    per_cycle=[move(1, arrested, loaded), spend(1, enzyme)])
    unwind = cycle(rate=activity * loaded * atp,
                   per_cycle=[move(1, loaded, released), form(1, particle), form(1, factor),
                              form(1, enzyme), move(1, atp, adp), form(1, pi)], publish_extent=True)


factor, precursor, recognized, arrested, loaded, released = states = tuple(
    cell.stock(nucleus, name, U) for name in (
        "free_rbm5", "rbm5_sensitive_pre", "rbm5_sensitive_u2", "rbm5_u2",
        "rbm5_u2_dhx15", "rbm5_released_pre",
    )
)
parts: tuple[Component, ...] = (
    # Assume 0.5 T unit recognition and 2 T residence before arrest.
    CapPartner(cap=precursor, partner=early.free_u2, occupied=recognized).named("rbm5_recognition"),
    Access(pool=recognized).named("rbm5_commitment_access"),
    BranchRejection(recognized=recognized, factor=factor, arrested=arrested, enzyme=late.dhx15,
                    loaded=loaded, particle=early.free_u2, released=released, atp=energy.atp_c,
                    adp=energy.adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
