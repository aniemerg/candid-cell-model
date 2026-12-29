"""Reversible assembly controls the shared V-ATPase during sustained demand.

Index the cytosolic face of a pooled endosomal membrane under cytosol. The
inactive stock counts matched V1 and VO sets, with both sectors retained over
this pulse. Assume supplied mRAVE encounters vacant sets under sustained
gradient dissipation. No other V-ATPase populations, leak or pH feedback.
"""

from cellmodel import (
    Component, Flow, Quantity, Stock, T, U, control, flow, parameter, reads_amount, reads_flow,
)
from runs.contributions.l10_exchange import pump
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PumpAssembly(Component):
    source = (
        "R03 CPX-10301 Description (ECO:0005547 inference, (0) counts unresolved). "
        "PMID 40646309 reports a DMXL1 or DMXL2, WDR7 and ROGDI heterotrimer "
        "and V1-VO assembly during lysosome reacidification in human cells. "
        "Use the DMXL1 form only, extending the assembly mechanism to endosomes. "
        "Assume comparable assembly and dissociation over a few T at 1 U mRAVE."
    )
    catalyst: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    demand: Flow = reads_flow(U / T)
    association = parameter(0.5 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    assemble = flow(source=inactive, target=assembled, rate=association * catalyst * inactive)
    separate = flow(source=assembled, target=inactive, rate=release * assembled)
    # One unit of assembled pump preserves the original effective ATP request.
    regulate = control(target=demand, replace=demand.baseline * assembled / (1 * U))


# Ideal H+ equivalents per accepted ATP, borrowing the mammalian brain
# c-ring model (PMCID PMC7324285). Gross transport only, not net acid or pH.
PROTONS_PER_ATP = 10 / 3
rave = cell.stock(cytosol, "dmxl1_mrave", U)
inactive = cell.stock(cytosol, "separate_v1_vo_sets", U)
assembled = cell.stock(cytosol, "assembled_v_atpase", U)
supply = synthesis(
    rave, 0.25 * U / T, source="Synthetic translation and maturation of active DMXL1 mRAVE.",
)
loss = degradation(
    rave, 0.25 / T, source="Assume mean lifetime of 4 T to see replacement during this pulse.",
)
assembly = PumpAssembly(
    catalyst=rave, inactive=inactive, assembled=assembled, demand=pump.hydrolyze,
)
parts: tuple[Component, ...] = (supply, loss, assembly)
# Synthetic balanced starting point for both assembly and mRAVE turnover.
start: dict[Stock, Quantity] = {rave: 1 * U, inactive: 1 * U, assembled: 1 * U}
