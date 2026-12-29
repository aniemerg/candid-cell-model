"""Cytosolic alpha-E-catenin competition, P35221 rows 864622 (IBA), 244450 (IEA).

Drees et al. Cell 2005, PMID 16325583. Biochemical assays support stronger
actin association of homodimers and suppression of Arp2/3-driven assembly.
Borrow the molecular form and direction. Exclude force-bearing cadherin
complexes and leave separately recruited WASH routes unchanged.
"""

from cellmodel import (
    Component, Flow, Quantity, Stock, T, U, control, cycle, flow, form, parameter,
    reads_amount, reads_flow, spend,
)
from runs.contributions.l01_arp import binding
from runs.contributions.destinations import filament
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SideExclusion(Component):
    source = (
        "Assume reversible dimer formation on the shared growth timescale. "
        "Two monomers per dimer. Approximate rapid filament side occupancy "
        "in the dilute-site limit by a free fraction 1/(1 + D/K). Set K "
        "to 0.5 U, half the largest dimer amount for 2 U input. No change "
        "to polymer mass. All rates illustrative."
    )
    single: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    neural: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    association: Flow = reads_flow(U / T)
    pairing = parameter(0.3 / (U * T), nonnegative=True)
    splitting = parameter(0.3 / T, nonnegative=True)
    affinity = parameter(2 / U, nonnegative=True)
    join = cycle(rate=pairing * single * single, per_cycle=[spend(2, single), form(1, pair)])
    split = cycle(rate=splitting * pair, per_cycle=[spend(1, pair), form(2, single)])
    # P26232. PMID 30013181 Fig 4c supports reduced F-actin-associated
    # ARP3 with the neuronal alpha-catenin actin-binding domain. Count
    # exposed domain equivalents on excess lattice. Assume one T at
    # 1 U polymer and 2 T residence. Borrow the dimer exclusion scale.
    capture = parameter(1 / (U * T), nonnegative=True)
    departure = parameter(0.5 / T, nonnegative=True)
    neural_weight = parameter(2 / U, nonnegative=True)
    occupy = flow(source=neural, target=engaged, rate=capture * neural * track)
    leave = flow(source=engaged, target=neural, rate=departure * engaged)
    competition = control(
        target=association, replace=association.baseline / (1 + affinity * pair + neural_weight * engaged),
    )


single = cell.stock(cytosol, "ctnna1_monomer", U)
pair = cell.stock(cytosol, "ctnna1_homodimer", U)
neural = cell.stock(cytosol, "accessible_ctnna2", U)
engaged = cell.stock(cytosol, "filament_associated_ctnna2", U)
exclusion = SideExclusion(single=single, pair=pair, association=binding.bind,
                          neural=neural, engaged=engaged, track=filament)
parts: tuple[Component, ...] = (exclusion,)
# Synthetic initially monomeric cohort, conserved as single + 2 * pair.
# Compare basal Arp2/3 binding at fixed epithelial input while varying
# neuronal input. Neural + engaged is constant and contains no ACTB.
start: dict[Stock, Quantity] = {single: 2 * U, pair: 0 * U, neural: 0 * U, engaged: 0 * U}
