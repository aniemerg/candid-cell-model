"""Q9NY91 surface SGLT3. Human transporter expressed in oocytes
(PMID 13130073) showed glucose-dependent sodium current without
detectable glucose transport. Interpret 20 mM D-glucose as apparent
activation midpoint, 20 U at the SGLT4 bath mapping of 1 mM/U.
Exclude methyl glucoside measurements and acidic proton current.

At matched glucose pulses compare sodium pump demand with versus
without this sensor. Each entry moves one Na from bath to cytosol.
No glucose is spent or delivered. Other sugar carriers can shorten
activation by depleting the bath.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_trarg1 import outside
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Sglt3(Component):
    source = (
        "Short inward sodium drive at fixed negative potential and "
        "near-neutral pH. Assume linear external sodium dependence "
        "and one-site glucose gating without ligand depletion. Choose "
        "0.15 U/T at unit sensor, 3 U external Na and half activation, "
        "one third the FXYD6 pump Na reference throughput."
    )
    surface: Stock = reads_amount(U)
    glucose: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    half = parameter(20 * U, within=(0.001, 1000))
    conductance = parameter(0.1 / (U * T), nonnegative=True)
    entry = flow(source=no, target=ni, rate=conductance * surface * no * glucose / (half + glucose),
                 publish_total=True)


sensor = cell.stock(cytosol, "surface_slc5a4", U)
route = Sglt3(surface=sensor, glucose=outside, no=sodium_out, ni=sodium_in)
parts: tuple[Component, ...] = (
    route,
    synthesis(sensor, 0 * U / T, source="Optional glucose-sensing membrane cohort."),
    degradation(sensor, 0.1 / T, source="Borrow SGLT4 residence of 10 T."),
)
start: dict[Stock, Quantity] = {sensor: 0 * U}
