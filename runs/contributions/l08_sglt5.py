"""Renal apical fructose entry in a finite bath.

A0PJK1 isoform 1, PMID 22212718 human SGLT5 transport assay.
Use the fructose Km 0.62 mM at 1 mM/U as in GLUT5. Assume rapidly
equilibrating fructose forms and no competing mannose. Borrow 1:1
Na coupling from the mannose reaction RHEA:72907. Compare KHK
trapping at fixed bath seed with and without surface SGLT5, leaving
intestinal sucrose release off. Net cycle extent counts both sugars
delivered and Na entering before pump recovery.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.contributions.l11_glut5 import fructose, outside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Sglt5(Component):
    source = (
        "Assume zero voltage and equal volumes as in SGLT4. At 3 U Na "
        "use its 0.45/T maximal turnover in both directions. At unit "
        "carriers combined dilute uptake with GLUT5 is below 0.9/T. "
        "Allow 2/T before rationing as on the cytosolic side."
    )
    carrier: Stock = reads_amount(U)
    na_o: Stock = reads_amount(U)
    na_i: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    km = parameter(0.62 * U, within=(0.001, 1000))
    turnover = parameter(0.15 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(bath, capacity=ceiling * bath, grant=proportional)
    capacity = turnover * carrier
    inward = cycle(rate=capacity * na_o * bath / (bath + cyt + km),
                   per_cycle=[move(1, na_o, na_i), move(1, bath, cyt)], publish_extent=True)
    outward = cycle(rate=capacity * na_i * cyt / (bath + cyt + km),
                    per_cycle=[move(1, na_i, na_o), move(1, cyt, bath)], publish_extent=True)


carrier = cell.stock(cytosol, "apical_slc5a10_iso1", U)
transport = Sglt5(carrier=carrier, na_o=sodium_out, na_i=sodium_in, bath=outside, cyt=fructose)
supply = synthesis(carrier, 0 * U / T, source="Optional renal surface pulse.")
loss = degradation(carrier, 0.1 / T, source="Assume SGLT4 scenario mean residence of 10 T.")
parts: tuple[Component, ...] = (transport, supply, loss)
start: dict[Stock, Quantity] = {carrier: 0 * U}
