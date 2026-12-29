"""Q9UKG4 RHEA:71951. Optional placenta-like surface NaS2.
Human NaS2 in Xenopus oocytes, PMID 15607730. At the NaS1 external
mapping of 10 mM/U use sulfate 0.38 mM / 10 = 0.038 U and sodium
22.77 mM / 10 = 2.277 U. The authors inferred possible 2:1 coupling
from a Hill slope of 1.6 ± 0.6. This is not a count of transported ions.
Adopt the curated three Na per sulfate as a conditional assumption.

At equal surface sulfate compare PAPSS1 activation with or without a
NaS2 pulse, holding background NaS1 fixed. SLC26A2 shares substrate.
NaS2 moves one sulfur into cytosol and transfers three Na per event.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_slc13a1 import outside, inside, sodium_out, sodium_in
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NaS2(Component):
    source = (
        "Approximate sodium cooperativity with integer slope two. "
        "Borrow NaS1 0.1/T maximal turnover. Assume independent sulfate "
        "occupancy, no competing anions and fixed short inward drive."
    )
    carrier: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    maximum = parameter(0.1 / T, nonnegative=True)
    ks = parameter(0.038 * U, within=(0.001, 1000))
    kn = parameter(2.277 * U, within=(0.001, 1000))
    _sodium = no * no / (no * no + kn * kn)
    entry = cycle(rate=maximum * carrier * _sodium * bath / (bath + ks),
                  per_cycle=[move(1, bath, cyt), move(3, no, ni)], publish_extent=True)


carrier = cell.stock(cytosol, "surface_slc13a4", U)
route = NaS2(carrier=carrier, bath=outside, cyt=inside, no=sodium_out, ni=sodium_in)
parts: tuple[Component, ...] = (
    route,
    synthesis(carrier, 0 * U / T, source="Optional surface pulse."),
    degradation(carrier, 0.05 / T, source="Borrow NaS1 lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U}
