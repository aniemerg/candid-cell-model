"""A serotonin cohort at the cytosolic face of the outer mitochondrial membrane.

P21397 GO:0008131 EXP 201718, GO:0042429 IDA 201730 for P21397-1 and
GO:0005741 ISS 201734. Human UniProt P21397 supports flavin-containing
oxidase. Use the supported primary monoamine serotonin, without inferring
turnover of the RHAG methylamine tracer. Count holoenzyme with tightly
bound FAD in two redox states. No free NAD consumption. Assume rapid
imine hydrolysis and buffer water and protons. PRDX5 sees the peroxide.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l05_catalase import cytosolic
from runs.contributions.l12_upb1 import ammonium
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MonoamineTurnover(Component):
    source = (
        "Two effective half reactions. Assume oxidation per unit enzyme "
        "in 1 T at unit donor and twice as fast reoxidation at unit O2. "
        "Only resting holoenzyme is supplied and retired."
    )
    resting: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    amine: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    nitrogen: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    reduction = parameter(1 / (U * T), nonnegative=True)
    recovery = parameter(2 / (U * T), nonnegative=True)
    limit = parameter(3 / T, nonnegative=True)
    access = share(resting, capacity=limit * resting, grant=proportional)
    deaminate = cycle(
        rate=reduction * resting * amine,
        per_cycle=[spend(1, resting), spend(1, amine), form(1, reduced),
                   form(1, aldehyde), form(1, nitrogen)],
        publish_extent=True,
    )
    reoxidize = cycle(
        rate=recovery * reduced * oxygen,
        per_cycle=[spend(1, reduced), spend(1, oxygen), form(1, resting), form(1, peroxide)],
        publish_extent=True,
    )


resting = cell.stock(cytosol, "outer_membrane_maoa_fad", U)
reduced = cell.stock(cytosol, "outer_membrane_maoa_fadh2", U)
serotonin = cell.stock(cytosol, "serotonin", U)
aldehyde = cell.stock(cytosol, "hydroxyindoleacetaldehyde", U)
oxygen = cell.stock(cytosol, "oxygen", U)
reaction = MonoamineTurnover(resting=resting, reduced=reduced, amine=serotonin, aldehyde=aldehyde,
                             nitrogen=ammonium, oxygen=oxygen, peroxide=cytosolic)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(resting, 0.025 * U / T, source="Assume balanced flavin loading and delivery."),
    degradation(resting, 0.1 / T, source="Assume 10 T mean resting lifetime."),
)
# No serotonin pulse by default. One U oxygen can restore four quarter-U enzyme cohorts.
start: dict[Stock, Quantity] = {
    resting: 0.25 * U, reduced: 0 * U, serotonin: 0 * U, aldehyde: 0 * U, oxygen: 1 * U,
}
