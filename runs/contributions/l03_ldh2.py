"""CPX-6598 human L-lactate dehydrogenase, A1B3 variant (LDH-2).

Complex Portal CPX-6598 (ECO:0005546, human table line 902): LDHA
P00338 x1 and LDHB P07195 x3. R-HSA-70506, RHEA:23444. Follows
l03_ldh3, which added A2B2 from the same two chain pools. With A4
(l03_ldha), B4 (l03_ldhb) and preassembled A3B1 (l06_ldh4) this
completes the five tetramers of the Markert reassortment series,
Science 140:1329 (1963).

Which subunit limits. One A chain and three B chains per tetramer.
B is spent three times faster, so an LDHB shortage limits A1B3
before it limits A2B2, and each A1B3 takes three chains from the B4
route and one from the A4 route.

What the assembled pool does. One A-type site and three B-type
sites with the l03_ldha and l03_ldhb rate laws and constants
(PMID 35646544, pH 7.4, reduction direction), a quarter and three
quarters of the 2/T per-tetramer turnover. Same cytosolic pyruvate,
lactate, NADH and NAD+ as the other isozymes. Additivity of sites
within a hybrid is assumed.

Mathieson PMID 29449567 Data 2 row 2395, LDHA 114.812 and 106.572 h,
is not applied. Lifetime matches the sibling isozymes at an assumed
20 T. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_ldha import HomotetramerExchange, chains as a_chains
from runs.contributions.l03_ldhb import B4Exchange, chains as b_chains
from runs.contributions.l06_ldh4 import lactate, nad, nadh
from runs.contributions.l10_pyruvate import pyruvate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class OneThreeAssembly(Component):
    source = (
        "Assumed. One A and three B chains per tetramer, "
        "intermediates collapsed. Same 0.25 U/T of tetramer at one U "
        "of each chain as the A2B2 route in l03_ldh3, so equal chain "
        "pools give equal A1B3 and A2B2. Random assortment would give "
        "4 to 6. Not imposed. Bilinear, not cubic in B, to keep the "
        "two mixed routes on one scale."
    )
    a: Stock = reads_amount(U)
    b: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    assembly = parameter(0.25 / (U * T), nonnegative=True)
    assemble = cycle(rate=assembly * a * b,
                     per_cycle=[spend(1, a), spend(3, b), form(1, active)], publish_extent=True)


active = cell.stock(cytosol, "active_ldh_a1b3", U)
parts: tuple[Component, ...] = (
    OneThreeAssembly(a=a_chains, b=b_chains, active=active).named("l03b_ldh2_assembly"),
    HomotetramerExchange(active=active, pyr=pyruvate, lac=lactate, oxidized=nad, reduced=nadh,
                         turnover=0.5 / T).named("l03b_ldh2_a_site"),
    B4Exchange(active=active, pyr=pyruvate, lac=lactate, oxidized=nad, reduced=nadh,
               turnover=1.5 / T).named("l03b_ldh2_b_sites"),
    degradation(active, 0.05 / T, source="Borrow LDH-4 lifetime of 20 T for the whole tetramer."),
)
# Chain pools keep their policies in l03_ldha and l03_ldhb. Idle
# until both messages are supplied. Illustrative: at fixed LDHA
# message raise LDHB message and follow the shift from A4 through
# A2B2 and A1B3 to B4, and lactate oxidation at low pyruvate.
start: dict[Stock, Quantity] = {active: 0 * U}
