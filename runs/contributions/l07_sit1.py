"""An optional apical carrier links extracellular glycine to SHMT1.

Q9NP91 RHEA:70691, PMID 33428810. Compare equal 1 U bath pulses at
0 and 1 U initial active surface SLC6A20. Each net uptake removes
one glycine, two sodium and one chloride from outside. Follow cytosolic
glycine use by reverse SHMT1 or GAR synthesis given the corresponding
substrates. Include GPR158-bound glycine when counting external loss.
Any simultaneous receptor cohort shares the bath by assumption, without
assuming normal coexpression in the same epithelium.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs import protein_turnover as pt
from runs.contributions import l10_nak as pump
from runs.contributions.l03_grin1 import glycine as outside
from runs.contributions.l05_shmt1 import glycine
from runs.contributions.l06_slc6a14 import chloride_in, chloride_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SitGlycine(Component):
    source = (
        "PMID 33428810, human SLC6A20 splice variants in HEK293T cells. "
        "Q9NP91 lists 19.7 and 30.98 micromolar for glycine. At an assumed "
        "fixed bath scale 20 micromolar per U use the lower value as a "
        "sensitivity case, 0.985 U, versus 1.549 U for the other. No "
        "variant assignment or measured Vmax. Borrow 1 U ion half-scales "
        "from SLC6A14 and assume one cycle per T at saturation. Inward "
        "initial uptake only, fixed driving force and no competing proline."
    )
    carrier: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    na_out: Stock = reads_amount(U)
    na_in: Stock = reads_amount(U)
    cl_out: Stock = reads_amount(U)
    cl_in: Stock = reads_amount(U)
    capacity = parameter(1 / T, nonnegative=True)
    half = parameter(0.985 * U, within=(0.001, 1000))
    uptake = cycle(
        rate=capacity * carrier * bath / (half + bath) * cl_out / (cl_out + 1 * U)
        * na_out / (na_out + 1 * U) * na_out / (na_out + 1 * U),
        per_cycle=[move(1, bath, internal), move(2, na_out, na_in), move(1, cl_out, cl_in)],
        publish_extent=True,
    )


surface = cell.stock(cytosol, "surface_slc6a20", U)
start: dict[Stock, Quantity] = {surface: 0 * U}
transport = SitGlycine(
    carrier=surface, bath=outside, internal=glycine, na_out=pump.sodium_out, na_in=pump.sodium_in,
    cl_out=chloride_out, cl_in=chloride_in,
)
parts: tuple[Component, ...] = (
    transport, pump.IonAccess(ion=outside).named("glycine_bath_access"),
    pt.synthesis(surface, 0 * U / T, source="Optional mature apical carrier supply."),
    pt.degradation(surface, 0.1 / T, source="Borrow SLC6A14 effective surface lifetime."),
)


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=surface).named("bl_l07_sit1_surface_access"),
)
