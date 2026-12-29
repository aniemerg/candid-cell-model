"""O95139 R-HSA-6799199 and PMC6056720. The human ND4 module
contains NDUFB6. Remove this chain from the optional complementary
sets supplied before ND5/ND4 accounting. This reservation order
does not imply that ND5 must bind before ND4 in vivo.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_mtnd5 import partners
from runs.contributions.l03_ndufv1 import ComplementarySet
from runs.contributions.l03_uqcrq import membrane_pulse
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class DistalReservation(ComplementarySet):
    source = (
        "One mature B6 per complementary set on the matrix face "
        "of the inner membrane. Assume 1 T association at unit "
        "stocks as for NDUFV1. No independent NADH oxidation."
    )


inserted = cell.stock(matrix, "inner_membrane_ndufb6", U)
other = cell.stock(matrix, "nd5_partner_sets_before_ndufb6", U)
# A set with B6 still lacks NDUFB7, which l03_ndufb7 adds from the
# CHCHD4-folded cohort before the set reaches MT-ND5 allocation.
before_b7 = cell.stock(matrix, "nd5_partner_sets_before_ndufb7", U)
parts: tuple[Component, ...]
start: dict[Stock, Quantity]
# Assume rapid insertion after TOM transit. Approximate loss of
# unassembled subunit from total human hepatocyte half-lives (h)
# PMID 29449567 row 2960 at an assumed 10 min/T.
loss = 0.693147 / (((117.025 + 138.161) / 2) * 6 * T)
parts, start = membrane_pulse("ndufb6", inserted)
parts += (
    DistalReservation(loaded=inserted, partners=other, complete=before_b7),
    Access(pool=inserted).named("ndufb6_access"),
    degradation(inserted, loss, source="Total half-life proxy for free NDUFB6."),
)
# At fixed other and MT-ND5 input vary B6 message and compare
# YME1L1 exposure before ND4 allocation. One inserted chain
# per reserved set stays committed through downstream assembly.
start.update({inserted: 0 * U, other: 0 * U, before_b7: 0 * U})
