"""Q9Y5K5. PMC7718437 Figs 2–4 support K48 branch
hydrolysis and enhancement by RPN13. Resolve the minimal free
K48/K63 branched triubiquitin pulse with soluble RPN13 outside
19S assembly. Each trimer contributes one monomer and a K63
dimer for AMSH or AMSH-LP. Do not apply this reaction to a K48
homopolymer or infer protein degradation. Hepatocyte 166000 copies
and half-lives 103.22/103.174 h (PMIDs 35579278, 29449567) mix
complexes and cannot set free abundance or lifetime in T.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l09_base19 import adrm1
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_ube2v1 import chain, ubiquitin
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Uch37Recruitment(InhibitorBinding):
    source = (
        "Assume one UCH37 per ADRM1 and competition with base "
        "incorporation during a short pulse. Borrow AMSH capture "
        "1/(U T) and release 0.5/T. Omit basal free activity."
    )


class Debranch(Component):
    source = (
        "Assume buffered water. Borrow 1 T cleavage from K63Recovery "
        "and 1 U midpoint to limit demand at high trimer abundance. "
        "Retain both enzyme and receptor upon substrate release."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    monomer: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    cut = cycle(rate=turnover * enzyme * substrate / (half + substrate),
                per_cycle=[spend(1, substrate), form(1, monomer), form(1, dimer)], publish_extent=True)


free, bound, trimer = (cell.stock(cytosol, name, U) for name in (
    "available_uchl5", "adrm1_uchl5", "free_branched_k48_k63_triub",
))
parts: tuple[Component, ...] = (
    Uch37Recruitment(inhibitor=free, partner=adrm1, bound=bound),
    Debranch(enzyme=bound, substrate=trimer, monomer=ubiquitin, dimer=chain),
    Access(pool=adrm1).named("adrm1_access"),
    Access(pool=free).named("free_uchl5_access"),
    synthesis(free, 0 * U / T, source="Optional soluble enzyme pulse."),
    degradation(free, 0.1 / T, source="Borrow 10 T free lifetime from AMSH."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, bound, trimer)}


# UCHL5 (UniProt Q9Y5K5, GO:0004843) supplies the cytosol pool read by Uch37Recruitment.
# Assume effective cytosolic competence at chain release. Deliver one subunit per chain and
# leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "UCHL5", free, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
