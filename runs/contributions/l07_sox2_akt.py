"""AKT-dependent stabilization of the existing nuclear SOX2 cohort.

OPM-P05019-P48431. PMID 28607354 places IGF1 upstream of RIT1/Akt
and Sox2 stabilization in mouse hippocampal precursors. Select the
human T116 convention (PMC7391717). Reuse active AKT1 downstream of
shared signaling. Its input may include other stimuli. No direct
IGF1 reaction, obligatory RIT1 dependence or cell-fate outcome assigned.

Transfer only the stability effect to a conditional MITF-M reporter
context. Compare equal SOX2 input with different active kinase pools.
The two forms have identical promoter kinetics. Longer free lifetime
can prolong SOX10 exclusion. Count one SOX2 and promoter per complex,
one phosphate retained on marked chains until loss. Omit reversal
during this pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l05_sox2 as s
from runs.contributions.l04_brf1_akt import nuclear_active as active
from runs.contributions.l05_mitf_gsk import MitfKinase, atp_c, adp_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class SoxStabilization(MitfKinase):
    source = "Read nuclear active AKT1 from l11_akt_nuclear. Assume rapid ATP access and unit 1/(U² T) transfer."


marked = cell.stock(nucleus, "sox2_t116p", U)
bound = cell.stock(nucleus, "mitf_m_sox2_t116p", U)
parts: tuple[Component, ...] = (
    SoxStabilization(enzyme=active, before=s.free, after=marked, atp=atp_c, adp=adp_c),
    s.locus.AlxBinding(factor=marked, vacant=s.locus.available, bound=bound).named("sox2_t116p_mitf"),
    s.Access(pool=marked).named("sox2_t116p_access"),
    degradation(marked, 0.05 / T, source="Assume twofold stabilization versus 10 T free SOX2 lifetime."),
)
start: dict[Stock, Quantity] = {marked: 0 * U, bound: 0 * U}
