"""Q8TAC2 UniProtKB, PMIDs 21118805 and 23625928. Transfer
qualitative in vitro K63 preference over K48 to cytosolic dimers
as a shortest-chain approximation. Compete with AMSH on released
USP53 tags and USP5 on the K48 product of triubiquitin trimming.
Count two ubiquitins per free or bound dimer before E1 recharging.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import expression_sources
from runs.contributions.l09_ankzf1 import di
from runs.contributions.l09_stambpl1 import K63Recovery
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_ube2v1 import chain, ubiquitin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class JosephinCut(K63Recovery):
    source = (
        "Reuse AMSH-LP kinetic form only. Assume equal capture "
        "1/(U T) and dissociation 0.5/T. Use 1/T cleavage for K63 "
        "and half that for K48 to represent direction only. Buffer water."
    )


enzyme, first, second = (
    cell.stock(cytosol, name, U) for name in ("active_josd2", "josd2_k63_diub", "josd2_k48_diub")
)
parts: tuple[Component, ...] = (
    JosephinCut(enzyme=enzyme, chain=chain, bound=first, monomer=ubiquitin).named("josd2_k63"),
    JosephinCut(enzyme=enzyme, chain=di, bound=second, monomer=ubiquitin, turnover=0.5 / T).named("josd2_k48"),
    *(Access(pool=s).named("josd2_" + label + "_access")
      for s, label in ((enzyme, "free"), (first, "k63"), (second, "k48"), (di, "k48_diub"))),
    synthesis(enzyme, 0 * U / T, source="Optional active JOSD2 pulse."),
    degradation(enzyme, 0.1 / T, source="Match free USP5 lifetime at 10 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (enzyme, first, second)}


# JOSD2 (UniProt Q8TAC2, GO:0004843) supplies the cytosol pool read by JosephinCut.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "JOSD2", enzyme, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
