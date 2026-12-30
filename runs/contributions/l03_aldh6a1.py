"""Matrix valine carbon reaches the existing propionyl carboxylase.

R03 Q02252 row 363528 (IMP) and 363539 (matrix, TAS). UniProt P31937
and Q02252 support two separate NAD reductions. One four-carbon input
yields one three-carbon acyl group and one bicarbonate. Pool stereoisomers
and assume productive forward flux with water and protons buffered.
Compare at fixed HIBCH pulse with and without ALDH6A1 activity. Follow
the shared carboxylase.capture.extent and the intervening semialdehyde.
"""

from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l03_hibch import hib
from runs.contributions.l03_oxidation import nad, nadh
from runs.contributions.l03_pdk4 import coa
from runs.contributions.l10_propionyl import bicarbonate, propionyl
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HIBOxidation(Component):
    source = (
        "UniProt P31937 catalytic activity. Ignore reverse reduction. "
        "Borrow the 0.4/T unit-pool rate of l03_oxidation for both "
        "dehydrogenases to compare competition under the common NAD cap."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    activity = parameter(0.4 / (U * U * T), nonnegative=True)
    oxidize = cycle(
        rate=activity * enzyme * substrate * oxidized,
        per_cycle=[spend(1, substrate), spend(1, oxidized), form(1, aldehyde), form(1, reduced)],
        publish_extent=True,
    )


class SemialdehydeAcylation(Component):
    source = (
        "GO:0004491 (PMID 2768248) and UniProt Q02252. Capture bicarbonate "
        "directly. The substrate product in the rate approximates low "
        "occupancy, pooling decarboxylation before CoA binding."
    )
    enzyme: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    acyl: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    activity = parameter(0.4 / (U * U * U * T), nonnegative=True)
    convert = cycle(
        rate=activity * enzyme * aldehyde * oxidized * free,
        per_cycle=[spend(1, aldehyde), spend(1, oxidized), spend(1, free),
                   form(1, acyl), form(1, carbon), form(1, reduced)],
        publish_extent=True,
    )


hibadh = cell.stock(matrix, "active_hibadh", U)
active = cell.stock(matrix, "active_aldh6a1", U)
aldehyde = cell.stock(matrix, "methylmalonate_semialdehyde", U)
first = HIBOxidation(enzyme=hibadh, substrate=hib, oxidized=nad, reduced=nadh, aldehyde=aldehyde)
second = SemialdehydeAcylation(enzyme=active, aldehyde=aldehyde, oxidized=nad, reduced=nadh,
                               free=coa, acyl=propionyl, carbon=bicarbonate)
# PMID 29449567 Data 2 row 186. Mean nondividing hepatocyte
# half-life as a matrix proxy, assuming 10 min per T.
loss = 0.693147 / (335.33 * 6 * T)
# HIBADH forms a 2-chain enzyme. Mature HIBADH counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
hibadh_assembly = homomer(
    "HIBADH", matrix, hibadh, ((1, 1, 2),),
    particles=False, association=2 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB P31937 (HIBADH), RHEA:17681, oligomer inferred by similarity. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
# ALDH6A1 forms a 4-chain enzyme. Mature ALDH6A1 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
aldh6a1_assembly = homomer(
    "ALDH6A1", matrix, active, ((1, 1, 2), (2, 2, 4)),
    particles=False, association=2 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB Q02252 (ALDH6A1), RHEA:76615, oligomer inferred by similarity. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    first, second,
    # HIBADH 267.575 and 303.228 h in the same hepatocytes, row 1998.
    synthesis(hibadh_assembly.chain, 0.693147 / (285.4015 * 6 * T) * (1 * U), source="Assume balanced HIBADH maturation at 1 U."),
    degradation(hibadh, 0.693147 / (285.4015 * 6 * T), source="Measured hepatocyte half-life, PMID 29449567 row 1998."),
    synthesis(aldh6a1_assembly.chain, loss * (1 * U), source="Assume balanced ALDH6A1 maturation at 1 U."),
    degradation(active, loss, source="Hepatocyte ALDH6A1 proxy above."),
)
# Track only semialdehyde generated from the upstream pulse.
start: dict[Stock, Quantity] = {hibadh: 1 * U, active: 1 * U, aldehyde: 0 * U}


# ALDH6A1 delivery ends at free chains. Assembly controls catalytic competence.
expression_birth = expression_sources.replace_supply(
    parts, "ALDH6A1", aldh6a1_assembly.chain, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)


# HIBADH delivery ends at free chains. Assembly controls catalytic competence.
expression_birth_hibadh = expression_sources.replace_supply(
    parts, "HIBADH", hibadh_assembly.chain, route="matrix", existing_message=True,
)
parts = expression_birth_hibadh.parts
start.update(expression_birth_hibadh.start)
parts = (*parts, *hibadh_assembly.parts)
start.update(hibadh_assembly.start)
parts = (*parts, *aldh6a1_assembly.parts)
start.update(aldh6a1_assembly.start)
