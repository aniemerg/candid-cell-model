"""Optional homotypic coupling of the shared cell to one finite neighbor.

R03 P36383 rows 251618 (assembly, ISS) and 251612 (coupling, NAS).
PMID 16373337 measured cAMP permeability in connexin-expressing cell
pairs including Cx45. Borrow the cargo identity only. Use the existing
cytosolic convention for a labeled outside reservoir with equal effective
volume. Neglect voltage, metabolism in the neighbor and undocked leakage.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l06_adrb1 import camp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Connexin45Coupling(Component):
    source = (
        "Each junction joins one local hexamer to a matching neighbor "
        "hemichannel. Assume continuous first-order assembly with a 1 T "
        "wait followed by stable docking on the same unit-pool timescale. "
        "At one U paired channels use symmetric 0.5/T passage, giving "
        "a 1 T decay time for an isolated concentration difference."
    )
    monomer: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    opposing: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    neighbor: Stock = reads_amount(U)
    assembly = parameter(1 / T, nonnegative=True)
    docking = parameter(1 / (U * T), nonnegative=True)
    permeability = parameter(0.5 / (U * T), nonnegative=True)
    form_half = cycle(
        rate=assembly * monomer * (1 / 6),
        per_cycle=[spend(6, monomer), form(1, local)],
    )
    dock = cycle(
        rate=docking * local * opposing,
        per_cycle=[spend(1, local), spend(1, opposing), form(1, paired)],
    )
    outward = flow(source=inside, target=neighbor, rate=permeability * paired * inside,
                   publish_total=True)
    inward = flow(source=neighbor, target=inside, rate=permeability * paired * neighbor,
                  publish_total=True)


monomer = cell.stock(cytosol, "gjc1_available", U)
local = cell.stock(cytosol, "gjc1_hemichannel", U)
opposing = cell.stock(cytosol, "neighbor_gjc1_hemichannel", U)
paired = cell.stock(cytosol, "gjc1_junction", U)
neighbor = cell.stock(cytosol, "neighbor_camp", U)
junction = Connexin45Coupling(monomer=monomer, local=local, opposing=opposing,
                              paired=paired, inside=camp, neighbor=neighbor)
parts: tuple[Component, ...] = (junction,)
# Supply 6 U local monomer with an adrenergic pulse. Compare with no
# opposing partner. Transport conserves camp + neighbor and local chain
# equivalents equal monomer + 6*(local + paired) over the closed pulse.
start: dict[Stock, Quantity] = {
    monomer: 0 * U, local: 0 * U, opposing: 1 * U, paired: 0 * U, neighbor: 0 * U,
}
