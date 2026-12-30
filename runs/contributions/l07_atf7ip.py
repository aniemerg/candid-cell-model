"""Redistribute one SETDB1 inventory between deposition and H3K9me3.

R-HSA-5159250, PMID 14536086 and 27732843. ATF7IP association
stabilizes nuclear SETDB1. Assume a reversible transition from the
CAF1-associated pool to an ATF7IP-bound state with other partners
buffered. Keep any displaced CAF1 available for return. No simultaneous
use of that SETDB1 unit for soluble H3 monomethylation.

At fixed SETDB1 arrival only the original cohort incurs the existing
loss. Protection in the bound state is an upper limit. Compare incoming
H3K9me1 with HP1 capture of H3K9me3 from a finite me2 pool. Each
trimethylation step draws one SAM, preserving K9 tail number.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import expression_sources
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_setdb1 import setdb1, sam, sah
from runs.contributions.l07_setdb2 import FinalMethyl, me2, me3
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Atf7ipBinding(BAF45Binding):
    source = "R-HSA-5159250. Assume one ATF7IP per SETDB1, 1/(U T) association and 2 T residence."


class Setdb1Trimethylation(FinalMethyl):
    source = "PMID 14536086. Borrow SETDB2 0.3/(U² T) effective transfer with permissive targeting."


factor = cell.stock(nucleus, "free_atf7ip", U)
active = cell.stock(nucleus, "atf7ip_setdb1", U)
parts: tuple[Component, ...] = (
    Atf7ipBinding(scaffold=setdb1, partner=factor, assembled=active),
    Setdb1Trimethylation(enzyme=active, substrate=me2, product=me3, sam=sam, sah=sah),
    RemodelerAccess(pool=setdb1).named("setdb1_exchange_access"),
    RemodelerAccess(pool=factor).named("atf7ip_access"),
    synthesis(factor, 0 * U / T, source="Optional ATF7IP pulse."),
    degradation(factor, 0.05 / T, source="Borrow SETDB1 20 T lifetime while free."),
)
start: dict[Stock, Quantity] = {factor: 0 * U, active: 0 * U}


# ATF7IP (UniProt Q6VMQ6) supplies the nucleus pool read by Atf7ipBinding.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "ATF7IP", factor, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
