"""Mitotic AURKA recycling after nuclear envelope breakdown.

R-HSA-4655404 infers human K258 SUMO1 from mouse. PMC3355891 reports
altered spindle localization in HeLa cells expressing mouse K249R,
without evidence for changed intrinsic kinase activity or degradation.
Model a transient spindle-associated fraction, not a stability change.
The optional mitotic AURKA cohort permits access to the former nuclear
UBC9 reserve as in l09_fbxl7 for SCF cores. Resolve the SUMO-dependent
increment only. Interpret polymer during this pulse as available spindle
lattice, with sparse binding that does not deplete tubulin dimers.
Return clients to the common pool for APC/FZR1 and SCF/FBXL7 tagging.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share,
)
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l09_arf import charged, free, released
from runs.contributions.l09_fbxl7 import client
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AuroraPartition(Component):
    source = (
        "Assume SUMO1-charged UBC9 transfer at the PCNA scale, "
        "1 T recruitment at 1 U polymer, and 2 T mean tag lifetime "
        "at 1 U generic active SUMO protease as for MDM2. "
        "Lump spindle dissociation with deconjugation. No assigned SENP isoform."
    )
    kinase: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    modifier: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    localized: Stock = reads_amount(U)
    protease: Stock = reads_amount(U)
    transfer = parameter(0.1 / (U * T), nonnegative=True)
    bind = parameter(1 / (U * T), nonnegative=True)
    edit = parameter(0.5 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(tagged, capacity=limit * tagged, grant=proportional)
    mark = cycle(
        rate=transfer * donor * kinase,
        per_cycle=[move(1, donor, empty), move(1, kinase, tagged)],
    )
    recruit = cycle(
        rate=bind * tagged * lattice,
        per_cycle=[move(1, tagged, localized)],
        publish_extent=True,
    )
    remove = cycle(
        rate=edit * protease * tagged,
        per_cycle=[move(1, tagged, kinase), form(1, modifier)],
    )
    detach = cycle(
        rate=edit * protease * localized,
        per_cycle=[move(1, localized, kinase), form(1, modifier)],
    )


active = cell.stock(cytosol, "mitotic_sumo_protease", U)
marked = cell.stock(cytosol, "sumo1_aurka", U)
spindle = cell.stock(cytosol, "spindle_sumo1_aurka", U)
reaction = AuroraPartition(
    kinase=client, donor=charged, empty=free, modifier=released,
    tagged=marked, lattice=polymer, localized=spindle, protease=active,
)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.1 * U / T, source="Assume balanced maturation at 1 U active enzyme."),
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, marked: 0 * U, spindle: 0 * U}
