"""Optional glial-like pulse with no added synaptic vesicle cohort.

Supply 1 U bath glutamate with surface EAAT2. Before other fluxes, each
entry adds one cytosolic glutamate, three sodium and one proton and
removes one potassium. Compare pump work and l10_mct1 lactate transport.
Model a maintained inward driving force over a short pulse. No reverse
mode, uncoupled anion flux, charge balance or membrane voltage prediction.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share,
)
from runs.contributions.l08_vglut1 import glutamate
from runs.contributions.l10_mct1 import h_in, h_out
from runs.contributions.l10_nak import sodium_in, sodium_out, potassium_in, potassium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class GlialEntry(Component):
    source = (
        "R03 P43004 rows 269162 and 269171 (IDA). PMID 26483543, human "
        "GLT-1 transport in HEK cells and oocytes, supports 3 Na and 1 H "
        "inward with glutamate, 1 K outward. Use independent illustrative "
        "saturation factors with half scales at the starting ion amounts "
        "and 1 U glutamate. Choose 0.1 U/T entry at those amounts and "
        "1 U carrier to match the shared reference pump turnover. Permit "
        "one extracellular proton pool per T for uptake including MCT1."
    )
    carrier: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    na_o: Stock = reads_amount(U)
    na_i: Stock = reads_amount(U)
    k_o: Stock = reads_amount(U)
    k_i: Stock = reads_amount(U)
    h_o: Stock = reads_amount(U)
    h_i: Stock = reads_amount(U)
    turnover = parameter(1.6 / T, nonnegative=True)
    ceiling = parameter(1 / T, nonnegative=True)
    access = share(h_o, capacity=ceiling * h_o, grant=proportional)
    _substrate = outside / (outside + 1 * U)
    _ions = (na_o / (na_o + 3 * U)) * (k_i / (k_i + 2 * U)) * (h_o / (h_o + 1 * U))
    enter = cycle(
        rate=turnover * carrier * _substrate * _ions,
        per_cycle=[move(1, outside, inside), move(3, na_o, na_i),
                   move(1, h_o, h_i), move(1, k_i, k_o)],
        publish_extent=True,
    )


carrier = cell.stock(cytosol, "surface_eaat2", U)
outside = cell.stock(cytosol, "glutamate_outside", U)
entry = GlialEntry(
    carrier=carrier, outside=outside, inside=glutamate, na_o=sodium_out, na_i=sodium_in,
    k_o=potassium_out, k_i=potassium_in, h_o=h_out, h_i=h_in,
)
supply = synthesis(carrier, 0 * U / T, source="No ongoing insertion in the optional pulse.")
loss = degradation(carrier, 0.1 / T, source="Assume 10 T surface lifetime as for SGLT1.")
parts: tuple[Component, ...] = (entry, supply, loss)
start: dict[Stock, Quantity] = {carrier: 0 * U, outside: 0 * U}
