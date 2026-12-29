"""P04843, UniProt P39656 and PMID 31831667, human OST structures.
Resolve subcomplex 1, retaining RPN2/DAD1/OST48 and STT3A/OST4
together as one preassembled remainder. Treat order relative to DC2
as bookkeeping. Compare CDH1 site misses after replacing a mature
core pulse with matched remainder and varying RPN1. Include every
downstream assembled OST-A state in the RPN1 and TMEM258 totals.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_krtcap2 import TransloconAdaptorAssembly, core
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RibophorinAssembly(TransloconAdaptorAssembly):
    source = (
        "Reuse two successive 1/(U T) encounters, first RPN1 with "
        "TMEM258 then docking to the remaining core. Assume stable "
        "incorporation over this ER pulse and no free subunit exchange."
    )


rpn1, anchor, pair, remainder = states = tuple(cell.stock(cytosol, name, U) for name in (
    "er_rpn1", "er_tmem258", "er_rpn1_tmem258", "er_stt3a_ost4_rpn2_dad1_ost48",
))
parts: tuple[Component, ...] = (
    RibophorinAssembly(core=rpn1, dc2=anchor, intermediate=pair, kcp2=remainder, complete=core),
    *(part for subunit in (rpn1, anchor) for part in (
        Access(pool=subunit).named("assembly_" + subunit.key.replace(".", "_")),
        synthesis(subunit, 0 * U / T, source="Optional membrane subunit supply."),
        degradation(subunit, 0.05 / T, source="Assume 20 T free lifetime as for DC2."),
    )),
)
# PMID 29449567 primary hepatocyte RPN1 half-lives 203.261 and
# 192.813 h mix assembly states and do not calibrate free loss in T.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
