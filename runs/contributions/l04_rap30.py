"""Make human TFIIF available by pairing RAP30 with shared RAP74.

UniProt P13984 and human TFIIF domain structure PDB 1F3U support
a minimal RAP30:RAP74 heterodimer. Resolve soluble assembly for a
separate optional allotment of scaffolds initially lacking both.
The older l07_tfiif.partial already contains RAP30. Do not charge it
again. As there, count recruitment as persistent initiation capacity.

Move 1 U of available scaffold to vacant and supply 1 U RAP74. Compare
0 vs 1 U RAP30 for Mediator docking and ACTB precursor supply. Count
each vacant site once across vacant, competent and docked states.
RAP74 partition into free, pair, committed and other shared sinks
competes with FCP1 contact. Numerical scales are illustrative.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import expression_sources
from runs.contributions.l04_mediator_pic import scaffold
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l07_tfiif import TfiifCompletion, gtf2f1
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class TfiifRecruitment(TfiifCompletion):
    source = "Assume 1/(U T) capture as for the RAP74-only completion."


rap30 = cell.stock(nucleus, "available_gtf2f2", U)
pair = cell.stock(nucleus, "soluble_rap30_rap74", U)
vacant = cell.stock(nucleus, "pic_missing_tfiif", U)
start: dict[Stock, Quantity] = {s: 0 * U for s in (rap30, pair, vacant)}
parts: tuple[Component, ...] = (
    # Borrow 2/(U T) and 0.5/T association and return. RAP74 access
    # is owned by l07_tfiib.
    CapPartner(cap=rap30, partner=gtf2f1, occupied=pair).named("tfiif_pairing"),
    TfiifRecruitment(alpha=pair, incomplete=vacant, competent=scaffold),
    Access(pool=rap30).named("free_rap30_access"),
    Access(pool=pair).named("paired_tfiif_access"),
    synthesis(rap30, 0 * U / T, source="Optional nuclear RAP30 supply."),
    degradation(rap30, 0.1 / T, source="Assume 10 T free lifetime as for TFIIB."),
)


# GTF2F2 (UniProt P13984, GO:0016251) supplies the nucleus pool read by CapPartner.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_gtf2f2 = measured_lifetime("GTF2F2", rap30)
parts = life_gtf2f2.renew(parts)
start.update(life_gtf2f2.start)
expression_birth = expression_sources.replace_supply(
    parts, "GTF2F2", life_gtf2f2.arrival, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
