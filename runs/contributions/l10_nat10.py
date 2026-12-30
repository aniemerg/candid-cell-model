"""One acetylation site per supplied nuclear RNA equivalent.

Q9H0A0 GO:0051392 RHEA:53876 and GO:0106162 IDA 674267-8 RHEA:58480.
Assume THUMPD1 available for eligible tRNA (human UniProt Q9H0A0).
mRNA evidence is disputed (PMID 30449621 and Molecular Cell 2024,
S1097276524002272). Supply that eligible cohort only as a sensitivity
case. No specific endogenous message assigned. Compare modified tRNA and
SAGA output after adding competing sites. Assume rapid nucleotide and
phosphate exchange, shared nuclear acetyl-CoA and buffered water.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs.contributions.l07_saga import acetyl_coa, coa
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import nucleus
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AcetylSiteCompetition(Component):
    source = (
        "Assume equal occupancy weights for two eligible site classes. "
        "One T saturated turnover at unit donor amounts, half occupancy "
        "at 1 U combined RNA. No claim of measured relative affinity."
    )
    enzyme: Stock = reads_amount(U)
    t: Stock = reads_amount(U)
    m: Stock = reads_amount(U)
    modified_t: Stock = reads_amount(U)
    modified_m: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capacity = parameter(1 / (U * U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    acetylate_t = cycle(
        rate=capacity * enzyme * acetyl * atp * t / (half + t + m),
        per_cycle=[spend(1, t), spend(1, acetyl), spend(1, atp), form(1, modified_t),
                   form(1, coa), form(1, adp), form(1, pi)],
        publish_extent=True,
    )
    acetylate_m = cycle(
        rate=capacity * enzyme * acetyl * atp * m / (half + t + m),
        per_cycle=[spend(1, m), spend(1, acetyl), spend(1, atp), form(1, modified_m),
                   form(1, coa), form(1, adp), form(1, pi)],
        publish_extent=True,
    )


active, trna, mrna, t_ac, m_ac = (
    cell.stock(nucleus, name, U)
    for name in ("active_nat10", "nat10_trna", "nat10_mrna", "ac4c_trna", "ac4c_mrna")
)
reaction = AcetylSiteCompetition(enzyme=active, t=trna, m=mrna, modified_t=t_ac, modified_m=m_ac,
                                  acetyl=acetyl_coa, coa=coa, atp=atp_c, adp=adp_c, pi=phosphate_c)
# Unit tRNA pulse. Supply acetyl donor explicitly in l07_saga.
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.1 * U / T, source="Assume balanced maturation at 1 U active enzyme."),
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, trna: 1 * U, mrna: 0 * U, t_ac: 0 * U, m_ac: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_nat10 = measured_lifetime("NAT10", active)
parts = life_nat10.renew(parts)
start.update(life_nat10.start)
