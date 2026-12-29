"""R-HSA-4539779. Type IV competes with II for alpha10beta1.

PMID 11572855, human recombinant I domains, supports Mg-dependent
collagen IV binding. Select secreted alpha112 with one accessible
contact before NC1 pairing. Use conditional alpha1 and alpha2 contacts
alongside alpha10. Omit other collagen IV compositions and assume
adequate Mg. Neither type IV chain preference nor receptor abundance
is inferred from soluble-domain measurements.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l02_col4a1 import secreted
from runs.contributions.l02_col16a1 import engaged as alpha1
from runs.contributions.l02_col22a1 import engaged as alpha2
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l02_itga10 import receptor, engaged
from runs.contributions.l12_krit1 import TalinAttachment, filament, talin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BasementContactAllocation(Component):
    source = "Use 3/T bound-state access as in type II, sharing contact loss with talin exchange."
    state: Stock = reads_amount(U)
    limit = parameter(3 / T, nonnegative=True)
    access = share(state, capacity=limit * state, grant=proportional)


contact, adhesion, first, second = states = tuple(
    cell.stock(cytosol, "collagen_iv_112_" + label, U)
    for label in ("itga10_itgb1", "itga10_itgb1_talin", "itga1_itgb1_talin", "itga2_itgb1_talin")
)
# Match type II exchange in both orders for alpha10. Assume half
# encounter for alpha2 versus its type II route to reflect weaker IV
# recognition. The ratio is illustrative, not a measured affinity.
parts: tuple[Component, ...] = (
    BasementContactAllocation(state=contact).named("alpha10_iv_contact_budget"),
    BasementContactAllocation(state=adhesion).named("alpha10_iv_adhesion_budget"),
    MatrixContact(receptor=receptor, matrix=secreted, bound=contact,
                  release=1 / T).named("alpha10_iv_contact"),
    MatrixContact(receptor=engaged, matrix=secreted, bound=adhesion).named("alpha10_iv_adhesion"),
    TalinAttachment(tracks=filament, tail=contact, talin=talin,
                    attached=adhesion).named("alpha10_iv_talin"),
    MatrixContact(receptor=alpha1, matrix=secreted, bound=first).named("alpha1_iv_adhesion"),
    MatrixContact(receptor=alpha2, matrix=secreted, bound=second,
                  association=0.5 / (U * T)).named("alpha2_iv_adhesion"),
)
# At matched alpha112 vary type II supply. Compare receptor occupancy
# and NC1 pairing. Count two alpha1(IV) and one alpha2(IV) per contact
# plus one talin in all states except unengaged alpha10 contact.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
