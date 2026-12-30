"""OPR-Q9NRP7-P08151. Fused (STK36) releases GLI1 from SUFU, the
opposing activity behind the signed edge.

PMID 10806483 (Murone et al. 2000, Nat Cell Biol): Gli is regulated
by the opposing activities of Fused and Suppressor of Fused, with Fu
counteracting SuFu-mediated repression of Gli. That is the step: SUFU
holds GLI1 and Fu relieves the hold. PMID 25241761 is a proximity
ligation survey of pathway interactions and PMID 17145710 a network
map; neither adds a rate, and a signed database edge gives no step on
its own.

Coded here: free STK36 binds the SUFU:GLI1 complex of l07_gli1_sufu
and releases one free GLI1 and one SUFU, returning the kinase. So
GLI1 reaches the nucleus, occupies its own intronic footprint and
raises its own message, and SUFU returns to the pool that retains new
GLI1; this is a second release route beside the PKA-marked one of
l09_gli1_pka, which the complex's existing policy already allocates.

Not asserted: the catalytic step. Fu is a kinase and SUFU
phosphorylation by Fu was established later and in Drosophila, so no
phosphate or ATP is charged here and the release stands for the
opposing activity the cited record measures. Also unresolved in
mammals: later work reported mouse Stk36 to be dispensable for
hedgehog signalling and needed instead for ciliogenesis, so this
route is a conditional pool at zero rather than a standing part of
the pathway. Nothing changes without a supplied STK36 cohort.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend,
)
from runs.contributions.l07_gli1_sufu import retained, sufu
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_gli1 import client
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FusedRelease(Component):
    source = (
        "PMID 10806483 opposing Fu and SuFu activities on Gli. Assume "
        "one STK36 per SUFU:GLI1 complex, 1/(U T) encounter and the "
        "2 T residence l07_gli1_sufu assumes for its own contacts, and "
        "a 1 T release once bound. All three assumed; the paper gives "
        "direction only. The kinase is retained and nothing is spent."
    )
    kinase: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    reader: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=association * kinase * complexed,
                 per_cycle=[move(1, complexed, engaged), spend(1, kinase)])
    detach = cycle(rate=off * engaged,
                   per_cycle=[move(1, engaged, complexed), form(1, kinase)])
    relieve = cycle(rate=release * engaged,
                    per_cycle=[spend(1, engaged), form(1, free), form(1, reader),
                               form(1, kinase)], publish_extent=True)


stk36 = cell.stock(cytosol, "available_stk36", U)
engaged = cell.stock(cytosol, "stk36_sufu_gli1", U)
# Newly supplied STK36 must acquire Mg(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_stk36
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import cytosol as stk36_location
from runs.nuclear_inventory import cell as stk36_inventory
from runs.contributions.l09_turnover import Access as stk36_access
stk36_unloaded = stk36_inventory.stock(stk36_location, "stk36_unloaded", U)
stk36_retirement = 0.05 / T

parts: tuple[Component, ...] = (
    Access(pool=stk36).named("l02_stk36_access"),
    Access(pool=engaged).named("l02_stk36_sufu_gli1_access"),
    FusedRelease(kinase=stk36, complexed=retained, engaged=engaged, free=client,
                 reader=sufu).named("l02_stk36_gli1_release"),
    synthesis(stk36_unloaded, 0 * U / T, source="Conditional ciliary STK36 supply. Assumed."),
    degradation(stk36_unloaded, stk36_retirement, source="Assume a 20 T free lifetime. Not measured."),
)
# The engaged state counts one STK36, one SUFU and one GLI1. Vary STK36
# at matched SUFU and compare nuclear GLI1, intron occupancy and the
# GLI1 message with the PKA-marked release.
start: dict[Stock, Quantity] = {stk36: 0 * U, engaged: 0 * U}
start[stk36_unloaded] = 0 * U
parts = (*parts,
    stk36_access(pool=stk36_unloaded).named("bl_stk36_unloaded_access"),
)
