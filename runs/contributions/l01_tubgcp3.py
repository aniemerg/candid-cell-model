"""Resolve GCP2 and GCP3 before gamma-tubulin loading.

Q96CW5. PMID 9566969 supports human gamma-tubulin association.
doi:10.1016/j.cell.2019.12.007 motivates paired GCP2/GCP3 units.
Adopt l12_tubg1 assembly order as bookkeeping, without inferring
a stable obligatory gamma-free intermediate. Hepatocyte total
~40400 copies/cell (PMID 35579278) does not identify free GCP3
or the conversion to U.

Replace direct pair input with separate subunits. Vary GCP3 at
matched GCP2 and compare TUBG1 loading and GCP6 incorporation.
Count one of each in empty, half-loaded and full small complexes,
five each per reserved or completed ring along this route.

UPB-Q96CW5-Q9BSJ2. Pairing now sets chain lifetime. Unpaired GCP2
and GCP3 are lost and paired or ring-incorporated chains are
protected, the rule l12_tubg1 applies to free TUBG1. PMID 35579278
EV2 Table 3 hepatocyte totals, GCP2 3.85e4 (row 8578) and GCP3
4.04e4 copies (row 8026), are near 1:1, consistent with little
unpaired excess. They do not measure a free lifetime. The 20 T
value is assumed and replaceable. Supply is off by default, so a
chain in excess of its partner decays instead of persisting, and
less of it remains for later pairing and TUBG1 loading.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import expression_sources
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tubg1 import pair
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SmallComplexBase(TransContact):
    source = (
        "Borrow TUBG1 1/(U T) capture and 10 T residence. Assume "
        "breakup requires loss of both gamma subunits."
    )


two = cell.stock(cytosol, "free_tubgcp2", U)
three = cell.stock(cytosol, "free_tubgcp3", U)
parts: tuple[Component, ...] = (
    Access(pool=pair, ceiling=4 / T).named("gcp2_gcp3_access"),
    SmallComplexBase(receptor=two, sites=three, occupied=pair, dissociation=0.1 / T),
    Access(pool=two).named("l01_free_tubgcp2_access"),
    Access(pool=three).named("l01_free_tubgcp3_access"),
    synthesis(two, 0 * U / T, source="Optional GCP2 chain supply."),
    synthesis(three, 0 * U / T, source="Optional GCP3 chain supply."),
    *(degradation(s, 0.05 / T, source=(
        "Assume a 20 T unpaired lifetime as for free TUBG1 in l12_tubg1. "
        "Chains in pairs, small complexes and rings are protected."
    )) for s in (two, three)),
)
start: dict[Stock, Quantity] = {two: 0 * U, three: 0 * U}


# TUBGCP2 (UniProt Q9BSJ2, GO:0043015) supplies the cytosol pool read by SmallComplexBase.
# Assume effective cytosolic competence at chain release. Deliver one subunit per chain and
# leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "TUBGCP2", two, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)


# TUBGCP3 (UniProt Q96CW5, GO:0043015) supplies the cytosol pool read by SmallComplexBase.
# Delay cytosolic competence by one effective folding step. Deliver one subunit per chain
# and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth_tubgcp3 = expression_sources.replace_supply(
    parts, "TUBGCP3", three, route="folding", existing_message=True,
)
parts = expression_birth_tubgcp3.parts
start.update(expression_birth_tubgcp3.start)
