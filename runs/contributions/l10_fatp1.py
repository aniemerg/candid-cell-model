"""Separate trapping by SLC27A1 from hypothetical facilitated passage.

At matched palmitate bath compare ligation alone and extra permeability
alone. Read net l08_fabp1 passage and both ACSL1 and FATP1 extents. Each
ligation transfers one free acid and CoA into acyl-CoA and converts one
ATP to AMP and PPi. Trapping alone can reduce outward passage.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, cycle, form, parameter, reads_amount, reads_flow, spend
from runs.contributions.l01_naa80 import coa
from runs.contributions.l03_bbox1 import acyl_c
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l05_pnpla2 import palmitate
from runs.contributions.l08_fabp1 import binding
from runs.contributions.l10_exchange import atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FattyAcidTrapping(Component):
    source = (
        "R03 Q6PCB7 GO:0004467 and GO:0005324. PMID 12937175 "
        "purified murine FATP1 supports C16:0 ligation. Borrow substrate "
        "choice and assume human effective activity matches l05_pnpla2 "
        "ACSL1. Direct permeation unresolved. Optional symmetric gain "
        "in 1/U preserves the passive equilibrium of l08_fabp1."
    )
    enzyme: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    cofactor: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    residue: Stock = reads_amount(U)
    diphosphate: Stock = reads_amount(U)
    inward: Flow = reads_flow(U / T)
    outward: Flow = reads_flow(U / T)
    gain = parameter(0 / U, nonnegative=True)
    ligation = parameter(1 / (U * U * U * T), nonnegative=True)
    entry = control(target=inward, replace=inward.baseline * (1 + gain * enzyme))
    exit_cell = control(target=outward, replace=outward.baseline * (1 + gain * enzyme))
    activate = cycle(
        rate=ligation * enzyme * acid * cofactor * donor,
        per_cycle=[spend(1, acid), spend(1, cofactor), spend(1, donor),
                   form(1, product), form(1, residue), form(1, diphosphate)],
        publish_extent=True,
    )


surface = cell.stock(cytosol, "active_membrane_slc27a1", U)
trap = FattyAcidTrapping(enzyme=surface, acid=palmitate, cofactor=coa, donor=atp_c,
                         product=acyl_c, residue=amp, diphosphate=ppi,
                         inward=binding.enter, outward=binding.exit_cell)
parts: tuple[Component, ...] = (
    trap,
    synthesis(surface, 0 * U / T, source="Conditional membrane cohort with no ongoing delivery."),
    degradation(surface, 0.1 / T, source="Assume ACSL1-like 10 T mean active lifetime."),
)
start: dict[Stock, Quantity] = {surface: 0 * U}
