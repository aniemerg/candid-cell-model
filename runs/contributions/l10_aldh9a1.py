"""Partition ALDH9A1 between carnitine precursor and beta-alanine.

P49189 GO:0047105 and GO:0005829. Human ALDH9A1 biochemical study
PMCID PMC6487263 supports the TMABAL substrate with NAD+. Represent
the competent cytosolic population and competing aldehydes, with water
and protons buffered. Compare added substrate at fixed 2-oxoglutarate,
tracking BBOX1 conversion and the same NADH used by LDH4.
"""

from runs.oligomerization import homomer
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs import expression_sources
from runs.contributions.l03_bbox1 import precursor
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l09_atp13a2 import aldehyde as apal
from runs.contributions.l12_upb1 import beta
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BetainePrecursorOxidation(Component):
    source = (
        "Assume net oxidation with saturable aldehyde and low free NAD+. "
        "Half occupancy at 0.5 U aldehyde and one T turnover at saturation "
        "with 1 U NAD+ are synthetic, comparable to the LDH interval."
    )
    enzyme: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    short: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    half = parameter(0.5 * U, within=(0.001, 1000))
    activity = parameter(1 / (U * T), nonnegative=True)
    # MAR04078 SMOX is owned by l09_atp13a2. Its C3 product can
    # reach ABAT via beta-alanine. Human ALDH9A1 BSR20190558
    # Table 1 and Fig 2D report roughly fivefold lower APAL Vmax.
    # Use the ratio with equal assumed midpoint for both aldehydes.
    relative = parameter(0.2, nonnegative=True)
    _available = activity * enzyme * oxidized / (half + aldehyde + short)
    recycle = cycle(
        rate=relative * _available * short,
        per_cycle=[spend(1, short), spend(1, oxidized), form(1, acid), form(1, reduced)],
        publish_extent=True,
    )
    oxidize = cycle(
        rate=_available * aldehyde,
        per_cycle=[spend(1, aldehyde), spend(1, oxidized), form(1, product), form(1, reduced)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_aldh9a1", U)
tmabal = cell.stock(cytosol, "trimethylaminobutyraldehyde", U)
reaction = BetainePrecursorOxidation(enzyme=active, aldehyde=tmabal, product=precursor,
                                     short=apal, acid=beta,
                                     oxidized=nad, reduced=nadh)
# ALDH9A1 forms a 4-chain enzyme. Mature ALDH9A1 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
aldh9a1_assembly = homomer(
    "ALDH9A1", cytosol, active, ((1, 1, 2), (2, 2, 4)),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB P49189 (ALDH9A1), RHEA:17985. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
# No additional substrate pulse in the reference condition.
parts: tuple[Component, ...] = (
    reaction,
    synthesis(aldh9a1_assembly.chain, 0.1 * U / T, source="Assume balanced maturation at 1 U active enzyme."),
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, tmabal: 0 * U}


# ALDH9A1 delivery ends at free chains. Assembly controls catalytic competence.
expression_birth = expression_sources.replace_supply(
    parts, "ALDH9A1", aldh9a1_assembly.chain, route="folding", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
parts = (*parts, *aldh9a1_assembly.parts)
start.update(aldh9a1_assembly.start)
