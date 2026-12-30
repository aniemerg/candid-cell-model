"""Nucleosome-bound HMGN1 enables an extra PCAF K14 transfer route.

P05114. PMID 16096646 reports nucleosome-dependent enhancement in
PCAF assays and cellular H3K14ac changes. PMC8341956 supports two
HMGN1 per saturated core. Resolve one contact per face, two per
nucleosome as in the HMGN3 contact budget. Approximate independently
accessible faces without asserting mixed complexes or cooperativity.
Do not translate PMID 8047885 into a universal Pol II rate change.

At fixed PCAF, HMGN3b and SAGA donor compare equal HMGN1 inputs with
and without the enhancement. Follow donor use, K14ac available to
SIRT1 and competing K9 writes. One contact and chain per occupied
face, one donor converted to CoA per write. K14 access remains under
l05_brpf3 after consolidation of the TFTC and PCAF site pools.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import protein_turnover as pt
from runs import expression_sources
from runs.contributions import l07_hmgn3 as h
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class HmgnTransfer(h.FacilitatedK14):
    source = "PMID 16096646. Borrow HMGN3a 0.075/(U³ T) increment per occupied face."


chain = cell.stock(nucleus, "free_hmgn1", U)
bound = cell.stock(nucleus, "bound_hmgn1", U)
start: dict[Stock, Quantity] = {chain: 0 * U, bound: 0 * U}
parts: tuple[Component, ...] = (
    pt.synthesis(chain, 0 * U / T, source="Optional nuclear HMGN1 pulse."),
    pt.degradation(chain, 0.1 / T, source="Assume free lifetime 10 T."),
    RemodelerAccess(pool=chain).named("hmgn1_access"),
    h.NucleosomeContact(reader=chain, free=h.free, bound=bound).named("hmgn1_contact"),
    HmgnTransfer(occupied=bound, enzyme=h.l07_pcaf.pcaf, donor=h.l07_saga.acetyl_coa,
                 acceptor=h.l07_tftc.k14_free, product=h.l07_tftc.k14_ac, coa=h.l07_saga.coa),
)


# HMGN1 (UniProt P05114, GO:0003682) supplies the nucleus pool read by NucleosomeContact.
# Combine folding and nuclear delivery into one effective transit. Count each completed
# chain once after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "HMGN1", chain, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
