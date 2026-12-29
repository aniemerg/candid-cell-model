"""Q8TEW0 on Q13009. Cortical PAR3 holds membrane TIAM1 in a state that
cannot load Rac1, which is the step behind the reported negative effect.

PMID 15723052 (Chen and Macara 2005, Nat Cell Biol, mammalian epithelial
cells and in vitro exchange assays) reports that PAR3 binds TIAM1
directly and inhibits its Rac exchange activity, and that PAR3 depletion
raises Rac1-GTP. The signed edge alone would not say where this happens
or what it costs; the step modelled here is the one the record gives:
occupancy of TIAM1 by PAR3, with loss of nucleotide exchange while
bound.

The downstream partner is Rac1. l01_tiam1 lets PIP2- and PIP3-docked
TIAM1 load Rac1-GDP with GTP, reading the docked cohorts as the rate's
enzyme term and leaving the free pool inactive. Capturing the
PIP2-docked cohort into a PAR3 complex therefore removes exactly that
enzyme term: no control over another component's rate is needed, and
rac1_gtp falls for every route that reads it, including PAK3 activation
and the ARMUS and kalirin reset. The partner is held, not spent: one
PAR3 and one TIAM1 stay in their own balances while bound, and release
returns both.

PAR3 pays for it too. The cortical PAR3 cohort of l02_polarity is the
same pool its CPX-6194 junction route draws on, so PAR3 that holds
TIAM1 is not available to assemble with PARD6G-PRKCI. The two
directions reported for this pair, PAR3 inhibiting TIAM1 and TIAM1
supporting junction assembly, therefore meet in one finite scaffold
pool here. That pool's ceiling is already declared by
l12_mark2.PolarityExclusion, which marks the same cortical cohort, so
this capture adds no policy of its own and is granted under that one.
The PIP2-docked TIAM1 cohort had no policy, so its owner l01_tiam1
declares one. Implemented here, not run.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend,
)
from runs.contributions.l01_tiam1 import basal
from runs.contributions.l02_polarity import cortex
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Par3Occupancy(Component):
    source = (
        "Measured direction only: PMID 15723052 reports inhibition of TIAM1 "
        "exchange activity by PAR3 and a rise in Rac1-GTP when PAR3 is "
        "depleted. No affinity, occupancy or residual activity is given. "
        "Assumed: complete loss of exchange while bound, the limiting case "
        "this cell uses for the Aurora mark on MCAK in l01_kif2c, so the "
        "comparison is between a fully held and a free cohort rather than a "
        "graded one; one PAR3 per TIAM1 with no cross-linking; and capture "
        "of the PIP2-docked membrane cohort rather than free or PIP3-docked "
        "TIAM1, because the cortical PAR3 cohort is the junction-proximal "
        "one and PAR3 contacts TIAM1 directly rather than through PARD6G or "
        "PRKCI. Capture from the other cohorts is not excluded by the "
        "record. Borrowed: 1 T association at unit partners and 2 T "
        "residence, the scales l01_tiam1 uses for its own lipid docking and "
        "l02_polarity for cortical association, so no new timescale enters. "
        "The lipid is implicit in the captured state: the PIP2 that "
        "l01_tiam1 charged for docking stays spent until release."
    )
    scaffold: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    hold = cycle(rate=bind * scaffold * docked,
                 per_cycle=[move(1, docked, pair), spend(1, scaffold)], publish_extent=True)
    let_go = cycle(rate=off * pair, per_cycle=[move(1, pair, docked), form(1, scaffold)])


pair = cell.stock(cytosol, "cortical_pard3_pip2_tiam1", U)
parts: tuple[Component, ...] = (
    Par3Occupancy(scaffold=cortex, docked=basal, pair=pair).named("l01b_pard3_tiam1_hold"),
)
# Compare rac1_gtp, PAK3 activation and junction PAR assembly across
# cortical PAR3 at a fixed TIAM1 and lipid supply. Count the pair once
# toward PAR3 and once toward TIAM1, and its PIP2 as still docked.
start: dict[Stock, Quantity] = {pair: 0 * U}
