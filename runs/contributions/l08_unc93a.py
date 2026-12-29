"""Q86WB7 RHEA:86427. PMID 41075780 Fig 2, human HEK293T
label accumulation supports UNC93A-dependent plasma membrane uptake.
Select free GlcNAc only, excluding GlcNAc-Asn and GlcN. The uptake
comparison does not establish microscopic reversibility, ion coupling,
Km or a direct ATP cost. Assume passive transport for illustration.

Compare NAGK trapping and ATP use at identical bath sugar and varied
surface UNC93A. Count external and free cytosolic GlcNAc together,
adding NAGK extent and subtracting lysosomal export and other inputs.
No parallel salvage or UDP donor synthesis is added here.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_glut1 import downhill
from runs.contributions.l09_hexb import sugar
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GlcnacPassage(Component):
    source = (
        "Use equal effective volumes and a dilute linear gradient. "
        "At unit surface carrier and 1 U difference match the unit "
        "NAGK flux at unit substrates. Allow both exit and NAGK to "
        "draw at this scale with a 2/T common access ceiling."
    )
    carrier: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    permeability = parameter(1 / (U * T), nonnegative=True)
    entry = flow(source=outside, target=inside,
                 rate=permeability * carrier * downhill.of(outside, inside), publish_total=True)
    release = flow(source=inside, target=outside,
                   rate=permeability * carrier * downhill.of(inside, outside), publish_total=True)


carrier = cell.stock(cytosol, "surface_unc93a", U)
outside = cell.stock(cytosol, "external_glcnac", U)
parts: tuple[Component, ...] = (
    GlcnacPassage(carrier=carrier, inside=sugar, outside=outside),
    Access(pool=sugar).named("free_glcnac_access"),
    synthesis(carrier, 0 * U / T, source="Optional mature carrier delivery."),
    degradation(carrier, 0.1 / T, source="Assume 10 T residence matching NAGK lifetime."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U, outside: 0 * U}
