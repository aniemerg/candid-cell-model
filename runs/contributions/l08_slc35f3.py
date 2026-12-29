"""Q8IY50 and A4IF30 RHEA:32751. Human transporter comparison (PMID 40972734).
Use the supplied apparent choline uptake Km 52.9 µM, or 0.529 U
on FLVCR2's 100 µM/U scale. The protein-normalized Vmax 149 pmol/min/mg
does not specify active surface abundance.
For SLC35F4 the same comparison gives 42.6 µM or 0.426 U and
79.8 pmol/min/mg. Use equal assumed turnover per accessible site,
leaving protein-normalized Vmax differences out of active site counts. No time conversion.

Only count transport-competent surface protein. Supply the existing
CHT1 bath. SLC35F3 can divert extracellular choline from ion-coupled
entry and contribute to CHKB phosphorylation. No tissue coexpression
or thiamine transport inferred from this assay.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l06_chkb import choline
from runs.contributions.l08_cht1 import outside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SurfaceCholine(Component):
    source = (
        "Short uptake pulse with permissive inward drive and no "
        "assigned counterion. Borrow 1/T saturated turnover from CHT1."
    )
    carrier: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    km = parameter(0.529 * U, within=(0.001, 1000))
    second_km = parameter(0.426 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    uptake = flow(source=bath, target=internal, rate=turnover * carrier * bath / (bath + km),
                  publish_total=True)
    uptake_f4 = flow(source=bath, target=internal,
                     rate=turnover * second * bath / (bath + second_km), publish_total=True)


carrier = cell.stock(cytosol, "surface_slc35f3", U)
second = cell.stock(cytosol, "surface_slc35f4", U)
route = SurfaceCholine(carrier=carrier, second=second, bath=outside, internal=choline)
parts: tuple[Component, ...] = (
    route,
    synthesis(second, 0 * U / T, source="Independent optional surface F4 pulse."),
    degradation(second, 0.1 / T, source="Assume the same 10 T residence as F3."),
    synthesis(carrier, 0 * U / T, source="Single optional surface cohort."),
    degradation(carrier, 0.1 / T, source="Assume 10 T mean residence as for TauT."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U, second: 0 * U}
