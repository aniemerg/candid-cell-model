"""K53 SUMO1 protects free DDX5 and changes HDAC1 partitioning.

R-HSA-3900177 and PMID 19995069. Resolve the nuclear p68 cofactor
fraction. Reduced polyubiquitylation motivates a limit where editing
precedes loss. The approximately threefold reported lifetime contrast
was between p68 and p72, so it cannot calibrate the effect of tagging
p68. Use the observed direction only. No helicase or ER output inferred.

With equal p68 and p72 pulses compare finite UBC9 charge versus zero.
Follow free p68 loss and HDAC1 distribution among p68, p72 and DNMT3A.
Bound forms must return before editing or loss. A marked p68 carries
one SUMO1 whether bound or free. SENP1 returns the mature tag to UBA2.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import protein_turnover as pt
from runs.contributions.l07_cbx4_sumo import hdac
from runs.contributions.l07_ddx17 import P72Capture, P72Marked
from runs.contributions.l07_dnmt1_sumo import DNMT1Conjugation
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_topors import Sin3aReset
from runs.contributions.l09_arf import charged, free, released
from runs.contributions.l10_senp import senp1
from runs.nuclear_inventory import cell, nucleus


class P68Tag(DNMT1Conjugation):
    source = "R-HSA-3900177. Assume effective 1/(U T) UBC9 transfer as for DDX17. E3 unresolved."


class P68Editing(Sin3aReset):
    source = "Assume generic SENP1 access to free tagged p68 at 1/(U T). Specificity unknown."


p68, tagged, basal, enhanced = (
    cell.stock(nucleus, f"p68_ddx5_{state}", U)
    for state in ("available", "sumo1_k53", "hdac1", "sumo1_k53_hdac1")
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (p68, tagged, basal, enhanced)}
parts: tuple[Component, ...] = (
    P68Tag(loaded=charged, spent=free, reader=p68, modified=tagged),
    P68Editing(protease=senp1, tagged=tagged, plain=p68, sumo=released),
    P72Capture(reader=hdac, free=p68, bound=basal).named("p68_basal_hdac1"),
    P72Marked(receptor=hdac, partner=tagged, held=enhanced).named("p68_marked_hdac1"),
    RemodelerAccess(pool=p68).named("ddx5_p68_access"),
    RemodelerAccess(pool=tagged).named("ddx5_tag_access"),
    pt.synthesis(p68, 0 * U / T, source="Optional p68 cofactor pulse."),
    pt.degradation(p68, 0.1 / T, source="Assume 10 T lifetime for free untagged DDX5."),
)
