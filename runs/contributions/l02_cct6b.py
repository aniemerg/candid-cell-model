"""Optional tissue-restricted route to the same finite folding slots.

Q92526, PMC2673902 and PMID 9013858 (mouse testis CCT subunit
identification). Assume analogous human incorporation at the zeta
position only for a supplied CCT6B pulse. PMID 30955883 motivates
shared prefoldin access without assigning paralog-specific clients.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, move, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.l01_cct5 import joined, three, missing_six
from runs.contributions.l02_folding import cct
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AlternateZeta(Component):
    source = (
        "Use l01_cct5 unit-input 1 T association and 2/T access budget "
        "for both last-subunit orders. Pair like rings for this cohort "
        "without assuming evidence for mixed double rings. Eight ADP "
        "preloaded per slot as before. RHEA:13065 energy demand remains "
        "on ATP-resolving clients, not free zeta subunits."
    )
    six: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    open_six: Stock = reads_amount(U)
    open_three: Stock = reads_amount(U)
    ring: Stock = reads_amount(U)
    slots: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(six, capacity=limit * six, grant=proportional)
    open_access = share(open_six, capacity=limit * open_six, grant=proportional)
    encounter = parameter(1 / (U * T), nonnegative=True)
    pairing = parameter(1 / (U * T), nonnegative=True)
    join = cycle(rate=encounter * core * six,
                 per_cycle=[move(1, core, open_three), spend(1, six)])
    close_three = cycle(rate=encounter * open_three * three,
                        per_cycle=[move(1, open_three, ring), spend(1, three)])
    close_six = cycle(rate=encounter * open_six * six,
                      per_cycle=[move(1, open_six, ring), spend(1, six)])
    pair = cycle(rate=pairing * ring * ring / 2,
                 per_cycle=[move(2, ring, slots)], publish_extent=True)


six = cell.stock(cytosol, "available_cct6b", U)
open_three = cell.stock(cytosol, "cct6b_ring_lacking_cct3", U)
ring = cell.stock(cytosol, "complete_cct6b_ring", U)
route = AlternateZeta(six=six, three=three, core=joined, open_six=missing_six,
                      open_three=open_three, ring=ring, slots=cct)
parts: tuple[Component, ...] = (
    route,
    synthesis(six, 0 * U / T, source="Supply only for a tissue-specific input."),
    degradation(six, 0.5 / T, source="Borrow free CCT6A 2 T lifetime."),
)
# At fixed CCT3, core and tubulin demand vary zeta-2 with scarce
# zeta-1 and compare client hydrolysis. Free + open_three + ring +
# twice pair extent counts surviving zeta-2 irrespective of client.
start: dict[Stock, Quantity] = {s: 0 * U for s in (six, open_three, ring)}
