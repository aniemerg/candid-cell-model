"""Human-GEM MAR04042 Q8N142. Optional muscle ADSS1 cohort.
Use AMPD1-derived IMP and ASPG-derived aspartate. Adenylosuccinate
joins the ADSS2 product for ADSL cleavage, returning AMP to PYGM
regulation and fumarate to cytosolic FH. Net cycle spends one GTP
and one aspartate per fumarate and ammonium. Buffer Mg and protons.
"""

from runs.oligomerization import homomer
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from cellmodel import move
from runs.contributions.l01_aspg import asp
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_fbp2 import fbp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_impdh1 import imp, intermediate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MuscleSynthetase(Component):
    source = (
        "PMID 12482871, mouse basic isozyme. Borrow competitive "
        "fructose-1,6-bisphosphate inhibition versus IMP in the "
        "subsaturating regime. Omit switch at substrate saturation. "
        "Assume unit inhibition and substrate scales, 1/T maximal "
        "turnover per site of the active dimer as for AMPD1."
    )
    enzyme: Stock = reads_amount(U)
    purine: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _capacity = turnover * enzyme * purine / (purine + 1 * U + inhibitor)
    synthesize = cycle(rate=_capacity * amino / (1 * U + amino) * donor / (1 * U + donor),
                       per_cycle=[move(1, purine, product), spend(1, amino),
                                  move(1, donor, spent), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "active_adss1_sites", U)
reaction = MuscleSynthetase(enzyme=active, purine=imp, amino=asp, donor=gtp, spent=gdp,
                            pi=phosphate_c, product=intermediate, inhibitor=fbp)
# ADSS1 forms a 2-chain enzyme. Mature ADSS1 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
adss1_assembly = homomer(
    "ADSS1", cytosol, active, ((1, 1, 2),),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.025 / T,
    source=("UniProtKB Q8N142 (ADSS1), RHEA:15753. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(adss1_assembly.chain, 0 * U / T, source="Optional active pulse without replenishment."),
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U, }
parts = (*parts, *adss1_assembly.parts)
start.update(adss1_assembly.start)
