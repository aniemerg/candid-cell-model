"""CPX-6594 human L-lactate dehydrogenase, A2B2 variant (LDH-3).

Complex Portal CPX-6594 (ECO:0005546, human table line 898): LDHA
P00338 x2 and LDHB P07195 x2. R-HSA-70513, RHEA:23444. The cytosol
already has A4 from LDHA chains (l03_ldha), B4 from LDHB chains
(l03_ldhb) and a preassembled A3B1 pool (l06_ldh4). The mixed
tetramer was missing, so the two chain pools never met.

Which subunit limits. A2B2 needs two of each chain, so the scarcer
chain pool bounds it, and every A2B2 formed removes two chains from
each homotetramer route. Hybridization of LDH subunits, Markert,
Science 140:1329 (1963), in vitro: chains reassort at random into
the five tetramers. That work gives proportions at equilibrium and
no assembly rate.

What the assembled pool does. Each subunit keeps its own active
site, so A2B2 is given two A-type and two B-type sites with the
l03_ldha and l03_ldhb rate laws and constants (PMID 35646544, pH 7.4,
reduction direction) at half the per-tetramer turnover each. It
converts cytosolic pyruvate and NADH to lactate and NAD+ and back,
on the same pools as the other isozymes, MPC and the lactate
carriers. Additivity of sites within a hybrid is assumed.

Mathieson PMID 29449567 Data 2 row 2395, LDHA 114.812 and 106.572 h
in non-dividing hepatocytes, is not applied. The sibling isozymes
use an assumed 20 T lifetime and A2B2 matches them for comparison.
Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_ldha import HomotetramerExchange, chains as a_chains
from runs.contributions.l03_ldhb import B4Exchange, chains as b_chains
from runs.contributions.l06_ldh4 import lactate, nad, nadh
from runs.contributions.l10_pyruvate import pyruvate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class MixedAssembly(Component):
    source = (
        "Assumed. Two A and two B chains per tetramer, dimer "
        "intermediates collapsed. 0.25 U/T of tetramer at one U of "
        "each chain, equal to either homotetramer route at one U of "
        "its chain. Random assortment at equal chains would favor "
        "A2B2 sixfold over each homotetramer. That weighting is not "
        "imposed, since the homotetramer routes are first order."
    )
    a: Stock = reads_amount(U)
    b: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    assembly = parameter(0.25 / (U * T), nonnegative=True)
    assemble = cycle(rate=assembly * a * b,
                     per_cycle=[spend(2, a), spend(2, b), form(1, active)], publish_extent=True)


active = cell.stock(cytosol, "active_ldh_a2b2", U)
parts: tuple[Component, ...] = (
    MixedAssembly(a=a_chains, b=b_chains, active=active).named("l03b_ldh3_assembly"),
    # Half of the 2/T per-tetramer turnover for each pair of sites.
    HomotetramerExchange(active=active, pyr=pyruvate, lac=lactate, oxidized=nad, reduced=nadh,
                         turnover=1 / T).named("l03b_ldh3_a_sites"),
    B4Exchange(active=active, pyr=pyruvate, lac=lactate, oxidized=nad, reduced=nadh,
               turnover=1 / T).named("l03b_ldh3_b_sites"),
    degradation(active, 0.05 / T, source="Borrow LDH-4 lifetime of 20 T for the whole tetramer."),
)
# Chain pools keep their policies in l03_ldha and l03_ldhb. Idle
# until both messages are supplied. Illustrative: at fixed LDHA
# message vary LDHB message and compare A4, B4 and A2B2 with lactate
# formed. Chains translated equal four per homotetramer plus two of
# each per A2B2 plus free chains.
start: dict[Stock, Quantity] = {active: 0 * U}
