"""USP33 rescues ubiquitinated ROBO1 back to the SLIT-ready surface pool.

Reactome R-HSA-8986083 (release 99): USP33 (Q8TEY7) removes ubiquitin
from polyubiquitinated ROBO1 at the plasma membrane, which stabilizes
ROBO1 and raises its surface amount. PMID 19706539 (cultured breast
cancer cells) and PMID 25242263 (colorectal cancer cells) show that
SLIT-ROBO1 inhibition of migration needs USP33. The summation states
that the ligases that ubiquitinate ROBO1 are unknown. No rate is
reported, and the route that removes tagged ROBO1 is not named.

The cell had surface ROBO1 and a cytoplasmic-face USP33 cohort, and
no tagged ROBO1. Three steps, the first and last effective:
free surface ROBO1 takes one charged package at an assumed rate
that absorbs the unknown ligase, its abundance and its regulation.
USP33 captures the tagged receptor and cleaves the tag, returning
ROBO1 to the surface pool and one uncharged package. Tagged ROBO1
that is not rescued in time is lost, the only ROBO1 loss so far.

Rescue is the reuse route and it competes with loss for the same
tagged stock. USP33 is the cohort shared with ADRB2 recycling, CP110
and beta-arrestin 2, so those clients lower ROBO1 rescue and are
lowered by it. Without the optional USP33 pulse every tagged ROBO1
is lost. Silent without a ROBO1 supply through l11_prrg4.

Compare surface ROBO1, SLIT2 occupancy, SRGAP1 recruitment and CDC42
reset at equal ER ROBO1 across USP33 pulses. Count ROBO1 also in
tagged and USP33-held stocks and in cumulative loss. SLIT2-bound
ROBO1 is not tagged here, a limit of scope. Implemented without
execution.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l01_robo1 import receptor
from runs.contributions.l09_ccnf import packages
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_usp21 import Usp21Capture, Usp21Hydrolysis
from runs.contributions.l09_usp33 import enzyme
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class RoboEffectiveTagging(Component):
    source = (
        "R-HSA-8986083 input form with unknown ligases. Assumed "
        "0.1/(U T) per unit charged package, a 10 T untagged surface "
        "lifetime at 1 U donor. One package stands for a chain of "
        "unresolved length. Replace when a ligase is identified."
    )
    receptor: Stock = reads_amount(U)
    package: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    tagging = parameter(0.1 / (U * T), nonnegative=True)
    tag = cycle(rate=tagging * receptor * package,
                per_cycle=[move(1, receptor, tagged), spend(1, package)], publish_extent=True)


class RoboCapture(Usp21Capture):
    source = (
        "Assumed, as for the other USP33 clients in l09_ccnf: one "
        "enzyme per tagged receptor, 1/(U T) capture, 0.5/T release."
    )


class RoboRescue(Usp21Hydrolysis):
    source = (
        "R-HSA-8986083. Assumed 1 T cleavage, borrowed from USP21, "
        "water buffered. The whole tag leaves as one uncharged "
        "package and the receptor returns untagged."
    )


tagged = cell.stock(cytosol, "tagged_surface_robo1", U)
held = cell.stock(cytosol, "usp33_tagged_surface_robo1", U)
parts: tuple[Component, ...] = (
    RoboEffectiveTagging(receptor=receptor, package=donor, tagged=tagged).named("l09_robo1_effective_tagging"),
    RoboCapture(inhibitor=enzyme, partner=tagged, bound=held).named("l09_usp33_bind_robo1"),
    RoboRescue(occupied=held, enzyme=enzyme, site=receptor, returned=packages).named("l09_usp33_edit_robo1"),
    degradation(tagged, 0.5 / T, source=(
        "Assume a 2 T tagged lifetime before removal by an unnamed route. "
        "USP33-held receptor is protected. The package is lost with it.")),
    Access(pool=tagged).named("l09_tagged_robo1_access"),
    Access(pool=held).named("l09_usp33_held_robo1_access"),
)
start: dict[Stock, Quantity] = {tagged: 0 * U, held: 0 * U}
