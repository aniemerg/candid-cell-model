"""Matrix valine carbon reaches the existing propionyl carboxylase.

R03 Q02252 row 363528 (IMP) and 363539 (matrix, TAS). UniProt P31937
and Q02252 support two separate NAD reductions. One four-carbon input
yields one three-carbon acyl group and one bicarbonate. Pool stereoisomers
and assume productive forward flux with water and protons buffered.
Compare at fixed HIBCH pulse with and without ALDH6A1 activity. Follow
the shared carboxylase.capture.extent and the intervening semialdehyde.
"""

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
parts: tuple[Component, ...] = (
    first, second,
    # HIBADH 267.575 and 303.228 h in the same hepatocytes, row 1998.
    synthesis(hibadh, 0.693147 / (285.4015 * 6 * T) * (1 * U), source="Assume balanced HIBADH maturation at 1 U."),
    degradation(hibadh, 0.693147 / (285.4015 * 6 * T), source="Measured hepatocyte half-life, PMID 29449567 row 1998."),
    synthesis(active, loss * (1 * U), source="Assume balanced ALDH6A1 maturation at 1 U."),
    degradation(active, loss, source="Hepatocyte ALDH6A1 proxy above."),
)
# Track only semialdehyde generated from the upstream pulse.
start: dict[Stock, Quantity] = {hibadh: 1 * U, active: 1 * U, aldehyde: 0 * U}


# ALDH6A1 (UniProt Q02252, RHEA:76615) supplies the matrix pool read by
# SemialdehydeAcylation.
# Reviewed human UniProtKB 2026_04 flags a transit peptide and mitochondrial location.
# Assume shared TOM, TIM23-PAM and MPP delivery to the matrix. Direct one chain to the free
# pool before assembly of 4 copies. Only the assembled pool supplies activity.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "ALDH6A1", active, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)


# HIBADH (UniProt P31937, RHEA:17681) supplies the matrix pool read by HIBOxidation.
# Reviewed human UniProtKB 2026_04 flags a transit peptide and mitochondrial location.
# Assume shared TOM, TIM23-PAM and MPP delivery to the matrix. Direct one chain to the free
# pool before assembly of 2 copies. Only the assembled pool supplies activity.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth_hibadh = expression_sources.replace_supply(
    parts, "HIBADH", hibadh, route="matrix", existing_message=True,
)
parts = expression_birth_hibadh.parts
start.update(expression_birth_hibadh.start)
