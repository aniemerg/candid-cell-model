"""Q8IY50, A4IF30, Q8WV83 and P0C7Q5 RHEA:32751. Human transporter comparison (PMID 40972734).
Use the supplied apparent choline uptake Km 52.9 µM, or 0.529 U
on FLVCR2's 100 µM/U scale. The protein-normalized Vmax 149 pmol/min/mg
does not specify active surface abundance.
For SLC35F4 the same comparison gives 42.6 µM or 0.426 U and
79.8 pmol/min/mg. SLC35G4 gives 14.6 µM or 0.146 U with
107 pmol/min/mg. UniProt Q8WV83 assigns 24 µM or 0.24 U
and 80.4 pmol/min/mg to SLC35F5 in the same study. Use equal assumed turnover per accessible site,
leaving protein-normalized Vmax differences out of active site counts. No time conversion.

Only count transport-competent surface protein. Supply the existing
CHT1 bath. The four carriers can divert extracellular choline from ion-coupled
entry and contribute to CHKB phosphorylation. No tissue coexpression
or thiamine transport inferred from this assay.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l06_chkb import choline
from runs.contributions.l08_cht1 import outside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


def surface_entry(label: str, protein: Stock, midpoint: Quantity) -> Component:
    class SurfaceCholine(Component):
        source = (
            "PMID 40972734. Short uptake pulse with permissive inward "
            "drive and no assigned counterion. Borrow 1/T turnover from CHT1."
        )
        carrier: Stock = reads_amount(U)
        bath: Stock = reads_amount(U)
        internal: Stock = reads_amount(U)
        km = parameter(midpoint, within=(0.001, 1000))
        turnover = parameter(1 / T, nonnegative=True)
        uptake = flow(source=bath, target=internal, rate=turnover * carrier * bath / (bath + km),
                      publish_total=True)

    return SurfaceCholine(carrier=protein, bath=outside, internal=choline).named(label)


carrier = cell.stock(cytosol, "surface_slc35f3", U)
second = cell.stock(cytosol, "surface_slc35f4", U)
f5 = cell.stock(cytosol, "surface_slc35f5", U)
g4 = cell.stock(cytosol, "surface_slc35g4", U)
route = surface_entry("slc35f3_uptake", carrier, 0.529 * U)
f4_entry = surface_entry("slc35f4_uptake", second, 0.426 * U)
f5_entry = surface_entry("slc35f5_uptake", f5, 0.24 * U)
g4_entry = surface_entry("slc35g4_uptake", g4, 0.146 * U)
cohort = (carrier, second, f5, g4)
parts: tuple[Component, ...] = (
    route, f4_entry, f5_entry, g4_entry,
    *(synthesis(s, 0 * U / T, source="Optional accessible surface cohort.") for s in cohort),
    *(degradation(s, 0.1 / T, source="Assume 10 T residence as for TauT.") for s in cohort),
)
# Compare individual pulses or split a fixed amount across surface forms.
start: dict[Stock, Quantity] = {s: 0 * U for s in cohort}
