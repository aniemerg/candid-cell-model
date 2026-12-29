"""OmniPath Q16654 to P08559. Human PDK4 acts directly on
E1 alpha sites 1 and 2 in PDC (PMIDs 11486000, 11485553).
Interpret the existing single mark as site 1 for this branch.
Allow a second hit before recovery. Focus on PDHA1, ignoring
isoform distinctions if the optional PDHA2 pulse is present.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l03_pdk4 import pdk4, phosphorylated, atp_m, adp_m
from runs.contributions.l03_pdp2 import pdp2, phosphate
from runs.contributions.l03_pdpr import pdp1, complex_pool, mg, regulation, calcium_response, matrix_calcium
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class SecondMark(Component):
    source = (
        "Assume half the first PDK4 coefficient for subsequent site 2. "
        "PMID 14644048 supports slower PDP2 action at multiple marks. "
        "Assume half the single-site rate for PDP2 and retain the "
        "Mg-sensitive PDP1 rate. Lump either first removal into the "
        "single inhibited class. Buffer water and protons."
    )
    kinase: Stock = reads_amount(U)
    one: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    magnesium: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    k = parameter(0.05 / (U * U * T), nonnegative=True)
    slow = parameter(0.3465 / (U * T), nonnegative=True)
    _pdp1 = (free * magnesium / (magnesium + regulation.k_free)
             + bound * magnesium / (magnesium + regulation.k_bound))
    add_mark = cycle(rate=k * kinase * one * donor,
                     per_cycle=[move(1, one, two), move(1, donor, spent)], publish_extent=True)
    remove_mark = cycle(rate=(regulation.activity * calcium_response(calcium) * _pdp1 + slow * second) * two,
                        per_cycle=[move(1, two, one), form(1, pi)], publish_extent=True)


double = cell.stock(matrix, "pdc_pdha1_phospho_sites_1_2", U)
parts: tuple[Component, ...] = (
    SecondMark(kinase=pdk4, one=phosphorylated, two=double, donor=atp_m, spent=adp_m,
               free=pdp1, bound=complex_pool, magnesium=mg, calcium=matrix_calcium, second=pdp2, pi=phosphate).named("pdk4_second_secondmark"),
)
# Count double once for PDC but twice for phosphate. Removing one
# phosphate still leaves E1 unavailable for pyruvate decarboxylation.
start: dict[Stock, Quantity] = {double: 0 * U}
