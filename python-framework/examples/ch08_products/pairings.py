"""The chapter's two fictional pairings. The contact lists are supplied for a teaching test."""

from .nascent import RNA, Contact, Job, Locus, Snapshot

L = Locus("L", chromosome_copy="one particular chromosome")
J1 = Job("J1", polymerase="p1", locus=L)
J2 = Job("J2", polymerase="p2", locus=L)
r1 = RNA("r1", origin=J1, stage="nascent")
r2 = RNA("r2", origin=J2, stage="nascent")

on_polymerases = (Contact("s1", "p1"), Contact("s2", "p2"))

pairing_I = Snapshot(
    running=(J1, J2),
    products=(r1, r2),
    contacts=(*on_polymerases, Contact("s1", "r1"), Contact("s2", "r2")),
)

pairing_II = Snapshot(
    running=(J1, J2),
    products=(r1, r2),
    contacts=(*on_polymerases, Contact("s1", "r2"), Contact("s2", "r1")),
)

# The job J1 has ended. Its product keeps its origin. It is no longer p1's current product.
after_J1 = Snapshot(running=(J2,), products=(r1, r2), contacts=pairing_I.contacts)
