"""Q9H4K7 RHEA:19669 and PMC7430652, human GTPBP5 supports
16S methylation. Test assisted MRM2 activity on MTERF4:NSUN4-bound
particles. Direct MRM2 reactions retain their existing background.
Only the added path accounts explicitly for SAM and GTP.

GP-Q96EH3-1902775. PMID 34135318 (Cipullo et al. 2021, cryo-EM of
mitoribosomes from human cell lines with GTPBP5 depleted or
overexpressed; abstract read, structures not re-read) resolves
consecutive mt-LSU assembly steps and reports that nine assembly
factors act together, that MTERF4 folding allows MRM2 methylation
and GTPBP5 with NSUN4 fine-tunes the rRNA, and, unexpectedly, that
the elongation factor mtEF-Tu takes part in mt-LSU assembly, binding
GTPBP5 much as it binds tRNA in elongation.

That last step was missing. The factor-bound particle now takes one
TUFM:GTP from the elongation pool of l03_terminal_arg before the
assisted transfer, and returns it with MTG2 at release. So assembling
large subunits and the ternary complexes of l03_m1g9, l03_vars2,
l03_terminal_arg and l03_tyr_extension draw on the same TUFM:GTP:
heavy assembly traffic withholds the factor from aminoacyl-tRNA
delivery, and scarce factor slows the assisted methylation branch,
leaving the direct MRM2 background. GTP hydrolysis stays with MTG2,
as the abstract assigns none to mtEF-Tu here. Implemented, not
executed.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_mettl8 import sam, sah
from runs.contributions.l03_mto1 import gdp
from runs.contributions.l03_terminal_arg import ready as tufm
from runs.contributions.l06_mterf4 import exposed, modified, mrm2
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_respiration import phosphate
from runs.contributions.l12_mocs1 import gtp
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class AssistedModification(Component):
    source = (
        "One matrix-facing MTG2 per exposed particle. Assume one GTP "
        "hydrolysis coupled to release after one MRM2 methyl transfer "
        "with buffered water and protons. Borrow MTERF4 unit association "
        "and processing times, assuming 1 U donor and fuel midpoints. "
        "mtEF-Tu: PMID 34135318 gives the interaction and no rate. "
        "Assume the same unit association and a 0.5/T return, as for "
        "the MALSU1 pair of l03_malsu1, so the factor-bound particle "
        "waits for TUFM:GTP but is not trapped by it."
    )
    factor: Stock = reads_amount(U)
    open_lsu: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    tufm: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    writer: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    fuel: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(
        rate=binding * factor * open_lsu,
        per_cycle=[spend(1, factor), move(1, open_lsu, bound)],
    )
    recruit = cycle(
        rate=binding * bound * tufm,
        per_cycle=[move(1, bound, docked), spend(1, tufm)], publish_extent=True,
    )
    departure = parameter(0.5 / T, nonnegative=True)
    undock = cycle(
        rate=departure * docked,
        per_cycle=[move(1, docked, bound), form(1, tufm)],
    )
    release = cycle(
        rate=activity * docked * writer * donor / (1 * U + donor) * fuel / (1 * U + fuel),
        per_cycle=[move(1, docked, marked), form(1, factor), form(1, tufm),
                   move(1, donor, spent), move(1, fuel, gdp), form(1, pi)], publish_extent=True,
    )


factor = cell.stock(matrix, "active_mtg2", U)
bound = cell.stock(matrix, "mtg2_bound_exposed_39s", U)
docked = cell.stock(matrix, "tufm_gtp_mtg2_bound_39s", U)
route = AssistedModification(factor=factor, open_lsu=exposed, bound=bound, tufm=tufm,
                             docked=docked, marked=modified,
                             writer=mrm2, donor=sam, spent=sah, fuel=gtp, gdp=gdp, pi=phosphate)
# Newly supplied MTG2 must acquire Mg(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_mtg2
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import matrix as mtg2_location
from runs.nuclear_inventory import cell as mtg2_inventory
from runs.contributions.l09_turnover import Access as mtg2_access
mtg2_unloaded = mtg2_inventory.stock(mtg2_location, "mtg2_unloaded", U)
mtg2_retirement = 0.05 / T

# MTG2 (UniProt Q9H4K7, RHEA:19669) supplies the matrix pool read by AssistedModification.
# Combine matrix entry and maturation into one effective transit. Assume one available site
# per mature chain, with any partners permissive.
# The empty message cohort replaces the optional zero supply. The initial protein is
# unchanged.
expression_birth = expression_sources.supply(
    "MTG2", mtg2_unloaded, 0 * U / T,
    source='Conditional imported MTG2 cohort.',
    route="matrix", existing_message=True,
)
parts: tuple[Component, ...] = (
    route, Access(pool=factor).named("mtg2_free_access"),
    # Return and assisted release both draw on the docked particle.
    Access(pool=docked).named("l03b_tufm_mtg2_39s_access"),
    *expression_birth.parts,
    degradation(mtg2_unloaded, mtg2_retirement, source="Borrow free GTPBP8 lifetime of 20 T."),
)
# Compare unit factor at high and low GTP. Each stalled particle
# withholds one dimer until release and subsequent marked exit.
# Each docked particle also holds one TUFM:GTP away from elongation.
# Illustrative: with an MTG2 cohort present compare assisted marking
# and matrix elongation at high and low TUFM:GTP.
start: dict[Stock, Quantity] = {factor: 0 * U, bound: 0 * U, docked: 0 * U}
start.update(expression_birth.start)
start[mtg2_unloaded] = 0 * U
parts = (*parts,
    mtg2_access(pool=mtg2_unloaded).named("bl_mtg2_unloaded_access"),
)
