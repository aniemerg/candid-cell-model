"""R-HSA-2484965. Present shed type XIII on fibronectin.

PMID 16091016 supports deposition on fibrillar FN. PMID 10713152
supports alpha1beta1 adhesion to collagen XIII. Assume the deposited
trimer retains a receptor-accessible site and occupies one matrix
patch otherwise available to alphaVbeta6. This excludes concurrent
use of the patch without asserting overlap of binding epitopes.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l02_col13a1 import released
from runs.contributions.l02_col16a1 import engaged
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l12_avb6 import vacant
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PresentedXIII(Component):
    source = (
        "Assume receptor must depart before the ectodomain leaves "
        "the fibril. Use 2/T access as for tenascin masking and 10 T "
        "matrix residence like laminin-332 anchoring. Assume type XVI "
        "unit receptor encounter and 2 T contact lifetime."
    )
    presented: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(presented, capacity=limit * presented, grant=proportional)


presented = cell.stock(cytosol, "fn1_collagen_xiii_ectodomain", U)
contact = cell.stock(cytosol, "fn1_collagen_xiii_alpha1beta1_talin", U)
parts: tuple[Component, ...] = (
    PresentedXIII(presented=presented),
    MatrixContact(receptor=released, matrix=vacant, bound=presented,
                  release=0.1 / T).named("xiii_fibronectin_deposition"),
    MatrixContact(receptor=engaged, matrix=presented, bound=contact).named("alpha1_xiii"),
)
# Vary Golgi FURIN and compare intact alphaVbeta6 and type XVI contacts.
# Both added states contain one FN patch and one ectodomain trimer,
# contact also one talin and one alpha1beta1. Hepatocyte abundance
# and lifetime estimates cannot set this exposed receptor fraction.
start: dict[Stock, Quantity] = {presented: 0 * U, contact: 0 * U}
