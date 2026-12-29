"""P39656. Does limited OST48 favor early transfer or late loop rescue?

Human structures PMID 31831667 and UniProt P39656 subcomplexes
1 and 3 support shared RPN1:TMEM258 and RPN2:DAD1:DDOST. Extend
module sharing to the STT3B cohort as a bookkeeping hypothesis.
Resolve one of each in stable assemblies, without prescribing
insertion order. DC2/KCP2 access on branch A follows l02_krtcap2.
Use one compatible oxidoreductase with STT3B, not two. ER membrane
states only, cytosol is their inventory index.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_ost import ost
from runs.contributions.l02_rpn1 import RibophorinAssembly, pair, remainder
from runs.contributions.l03_timm23_import import PamCompletion
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class OstSubcomplexThree(RibophorinAssembly):
    source = "Assume RPN2:DAD1 precedes OST48 incorporation at the RPN1 unit assembly scale."


class OstDock(PamCompletion):
    source = "Lump one stable docking event per subcomplex at 1/(U T) as for OST-A."


(rpn2, dad1, ddost, binary, triple, branch_a, branch_b, waiting) = states = tuple(
    cell.stock(cytosol, "er_" + name, U) for name in (
        "rpn2", "dad1", "ddost", "rpn2_dad1", "rpn2_dad1_ddost",
        "stt3a_ost4", "stt3b_ost4_oxidoreductase", "ost_b_lacking_rpn1_tmem258",
    )
)
# Mathieson PMID 29449567 Data 2 row 1164 total primary hepatocyte
# DDOST half-lives 290.479 and 357.485 h. Apply mean to unassembled
# subunits only as a sensitivity case with 10 min/T from l03_slc25a13.
loss = 0.693147 / (323.982 * 6)
parts: tuple[Component, ...] = (
    Access(pool=pair).named("rpn1_tmem258_access"),
    Access(pool=triple).named("ost48_trimer_access"),
    Access(pool=ddost).named("ddost_free_access"),
    OstSubcomplexThree(core=rpn2, dc2=dad1, intermediate=binary, kcp2=ddost, complete=triple),
    OstDock(subunit=triple, partners=branch_a, channel=remainder).named("ddost_to_a"),
    OstDock(subunit=triple, partners=branch_b, channel=waiting).named("ddost_to_b"),
    OstDock(subunit=pair, partners=waiting, channel=ost).named("rpn1_to_b"),
    synthesis(ddost, 0 * U / T, source="Optional inserted DDOST input."),
    degradation(ddost, loss / T, source="Hepatocyte proxy for free DDOST only."),
)
# Replace matching preassembled pools and vary STT3B sets at fixed
# DDOST. Compare skipped loops and their rescue at equal LLO supply.
# Count DDOST in triple, both remainders, all downstream assemblies
# and occupied complexes, accounting for intact enzyme losses.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
