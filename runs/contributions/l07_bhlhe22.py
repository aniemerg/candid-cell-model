"""R-HSA-9761110 and PMID 22284184, mouse neuronal evidence.

Resolve a BHLHE22 homodimer at CDH11 intron 1 before PRDM8 capture.
Only the complete complex represses. No specific histone substrate
assigned. For a permissive neuronal comparison supply 0.001 U matching
intron sites and an active CDH11 cohort. Treat the existing active
template as input without requiring neuronal ZEB2-Sp1 coexpression.
Assume independent promoter and intron occupancy on that same cohort.

Hold dimer input fixed and vary PRDM8. One occupied intron retains two
BHLHE22 monomers, one silent intron also holds PRDM8. Both canonical
and variant output lose the same fraction of nascent input, freeing
U2 for other messages. Mature RNA pulses remain unaffected.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, function, reads_amount, reads_flow
from runs.contributions import l04_cdh11_splicing as splice
from runs.contributions.l07_cdh11 import CadherinMessage
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_srebp1_release import LdlrBinding
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


@function(units_of="rate")
def permissive(rate: Quantity, vacant: Quantity, bound: Quantity, silent: Quantity) -> Quantity:
    total = vacant + bound + silent
    return rate * ((vacant + bound) / total) if total.value else rate


class IntronBinding(LdlrBinding):
    source = "Assume concerted homodimer capture at 1/(U² T) and 2 T residence."


class PrdmRecruitment(BAF45Binding):
    source = "PMID 22284184. Borrow 1/(U T) association and 0.5/T release."


class IntronSilencing(Component):
    source = "Assume complete repression on PRDM8 occupancy of the intronic element."
    incoming: Flow = reads_flow(U / T)
    vacant: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    silent: Stock = reads_amount(U)
    reduce_output = control(target=incoming, replace=permissive.of(incoming.baseline, vacant, bound, silent))


bhlhe22, prdm8, site, bound, silent = (cell.stock(nucleus, name, U) for name in (
    "free_bhlhe22", "free_prdm8", "cdh11_intron1", "cdh11_intron1_bhlhe22", "cdh11_intron1_bhlhe22_prdm8",
))
primary, = (p for p in splice.parts if isinstance(p, CadherinMessage))
parts: tuple[Component, ...] = (
    *(synthesis(p, 0 * U / T, source="Optional neural expression only.") for p in (bhlhe22, prdm8)),
    *(degradation(p, 0.1 / T, source="Assume ZEB2-like 10 T free lifetime.") for p in (bhlhe22, prdm8)),
    *(RemodelerAccess(pool=p).named("intron_access_" + p.key.replace(".", "_"))
      for p in (bhlhe22, prdm8, bound)),
    IntronBinding(factor=bhlhe22, site=site, bound=bound),
    PrdmRecruitment(scaffold=bound, partner=prdm8, assembled=silent),
    IntronSilencing(incoming=primary.transcribe, vacant=site, bound=bound, silent=silent),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (bhlhe22, prdm8, site, bound, silent)}
