"""Q6IN84 RHEA:47776 PMIDs 25074936 and 35177605. Select
human matrix MRM1 and the 16S G1145 ribose. Test a cohort
available before RPUSD4 without imposing an obligatory mark.
The FASTKD2 path retains unspecified G1145 occupancy.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l03_fastkd2 import before
from runs.contributions.l03_mettl8 import sam, sah
from runs.contributions.l03_nsun4 import SmallSubunitMark
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class LargeSubunitRiboseMark(SmallSubunitMark):
    source = (
        "MRM1 consumes one SAM and releases one SAH per Gm1145. "
        "Borrow NSUN4 unit donor and RNA midpoints and saturated "
        "1/T turnover, with buffered protons."
    )


class ParticleExit(Component):
    source = (
        "Assume either particle state can proceed to RPUSD4 with "
        "1 T mean residence. No inferred catalytic dependence of "
        "pseudouridylation on Gm1145."
    )
    particle: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    rate_constant = parameter(1 / T, nonnegative=True)
    pass_on = flow(source=particle, target=available, rate=rate_constant * particle, publish_total=True)


active = cell.stock(matrix, "active_mrm1", U)
bare = cell.stock(matrix, "rnr2_before_gm1145", U)
marked = cell.stock(matrix, "rnr2_gm1145", U)
# MRM1 (UniProt Q6IN84, RHEA:47776) supplies the matrix pool read by LargeSubunitRiboseMark.
# Reviewed human UniProtKB 2026_04 flags a transit peptide and matrix location. Assume
# shared TOM, TIM23-PAM and MPP delivery to the matrix. Assume one available site per mature
# chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "MRM1", active, 0.05 * U / T,
    source='Balance unit MRM1 delivery.',
    route="matrix", existing_message=True,
)
parts: tuple[Component, ...] = (
    LargeSubunitRiboseMark(enzyme=active, donor=sam, product=sah, unmarked=bare, marked=marked),
    ParticleExit(particle=bare, available=before).named("pass_g1145"),
    ParticleExit(particle=marked, available=before).named("pass_gm1145"),
    Access(pool=bare).named("g1145_access"),
    *expression_birth.parts,
    degradation(active, 0.05 / T, source="Borrow NSUN4 mean lifetime of 20 T."),
)
# Compare SAM availability for TRMT61B at matched bare input.
# MRM1 donor use equals residual marked plus marked exit.
start: dict[Stock, Quantity] = {active: 1 * U, bare: 0 * U, marked: 0 * U}
start.update(expression_birth.start)
