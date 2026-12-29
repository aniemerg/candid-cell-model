"""Optional epithelial SGLT1 pulse at the existing finite glucose boundary.

Assume equal effective volumes and zero voltage. With unclipped requests
net transport vanishes at glucose_in/glucose_out = (Na_out/Na_in)^2.
Track net sugar delivery as inward minus outward extent, twice that many
Na equivalents enter. The shared Na/K pump spends ATP restoring the gradient.
Keep the other sodium fluxes and GLUT4 background equal across comparisons.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l08_trarg1 import glucose, outside
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SodiumGlucoseTransport(Component):
    source = (
        "R03 P13866 GO:0005412 IDA 172583–7 supports glucose symport. "
        "Use 2 Na per sugar based on PMID 8599647 human SGLT1 reversal "
        "potentials in oocytes with alpha-methylglucose, rather than inferring "
        "coupling from the generic GO equation. Ignore leak and binding "
        "asymmetry. Symmetric mass action gives a 0.45/T gross transport "
        "hazard at 3 U sodium and 1 U surface transporter on either side."
    )
    active: Stock = reads_amount(U)
    na_i: Stock = reads_amount(U)
    na_o: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    activity = parameter(0.05 / (U * U * U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(bath, capacity=limit * bath, grant=proportional)
    inward = cycle(
        rate=activity * active * na_o * na_o * bath,
        per_cycle=[spend(2, na_o), spend(1, bath), form(2, na_i), form(1, inside)],
        publish_extent=True,
    )
    outward = cycle(
        rate=activity * active * na_i * na_i * inside,
        per_cycle=[spend(2, na_i), spend(1, inside), form(2, na_o), form(1, bath)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "surface_slc5a1", U)
carrier = SodiumGlucoseTransport(
    active=active, na_i=sodium_in, na_o=sodium_out, inside=glucose, bath=outside,
)
supply = synthesis(active, 0 * U / T, source="No further insertion during the defined surface pulse.")
loss = degradation(active, 0.1 / T, source="Illustrative mean surface lifetime 10 T.")
parts: tuple[Component, ...] = (carrier, supply, loss)
# Supply 1 U transporter and 1 U outside glucose to select this epithelial cohort.
start: dict[Stock, Quantity] = {active: 0 * U}
