"""R-HSA-9840807. Yamano et al. PMID 32556086 report recruitment
of ATG9A vesicles via OPTN. Model a contact between membranes,
not insertion of ATG9A into the mitochondrial outer membrane.
Represent both cytosol-facing sites with their existing handles.
Compare the mobile ATG9A available for SNX30-dependent site
progression with and without a pulse of marked mitochondrial patches.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_optn_lc3 import target, docking, closed
from runs.contributions.l11_snx30 import mobile
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class OptnContact(Component):
    source = (
        "Assume one accessible ATG9A per pS172-TBK1:pS177-OPTN:K63Ub patch. "
        "Assume association and escape at 1/T for unit partners. Take "
        "LC3B-PE capture time from l03_optn_lc3 and assume immediate "
        "ATG9A retrieval at closure. Basal parallel capture remains."
    )
    patch: Stock = reads_amount(U)
    atg9: Stock = reads_amount(U)
    contact: Stock = reads_amount(U)
    lc3: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    recruit = cycle(rate=association * patch * atg9,
                    per_cycle=[spend(1, patch), spend(1, atg9), form(1, contact)])
    escape = cycle(rate=release * contact,
                   per_cycle=[spend(1, contact), form(1, patch), form(1, atg9)])
    close = cycle(rate=capture * contact * lc3,
                  per_cycle=[spend(1, contact), spend(1, lc3), form(1, carrier), form(1, atg9)],
                  publish_extent=True)


contact = cell.stock(cytosol, "mito_k63ub_ps172_tbk1_ps177_optn_atg9a", U)
parts: tuple[Component, ...] = (
    OptnContact(patch=target, atg9=mobile, contact=contact, lc3=docking, carrier=closed),
    Access(pool=target).named("optn_marked_patch_access"),
    Access(pool=mobile).named("mobile_atg9a_access"),
    Access(pool=docking).named("optn_lc3b_pe_access"),
    Access(pool=contact).named("optn_atg9a_contact_access"),
)
# Add contact once to both the ATG9A and marked patch balances.
start: dict[Stock, Quantity] = {contact: 0 * U}
