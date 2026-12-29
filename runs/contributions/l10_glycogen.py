"""Extension of preprimed glycogen ends during a defined UDP-glucose pulse.

R03 CPX-26491 Description, GO:0004373 (ECO:0000353 physical evidence).
doi:10.1038/s41594-022-00799-3 used 100 nM human GYS1-GYG1, 1 mM
UDP-glucose, 0.5 mg/ml glycogen and 10 mM Glc6P in an activity assay.
Represent the competent complex with permissive Glc6P and pre-existing
acceptor ends. No conversion from assay concentrations to U. The amount
of active enzyme absorbs occupancy of ends and rapid rebinding after
release. Count new glucosyl residues, excluding primer and branching.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_glycan import udp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GlycogenExtension(Component):
    source = (
        "CPX-26491, one UDP released per glucosyl addition. Approximate low "
        "donor regime with bilinear activity, assuming 1/e depletion in "
        "2 T at 1 U active complex. UDP-glucose is distinct from UDP-GlcNAc."
    )
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    residues: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    extend = cycle(
        rate=activity * active * donor,
        per_cycle=[spend(1, donor), form(1, residues), form(1, released)],
        publish_extent=True,
    )


complex_gys1 = cell.stock(cytosol, "active_gyg1_gys1", U)
udp_glucose = cell.stock(cytosol, "udp_glucose", U)
glycogen = cell.stock(cytosol, "glycogen_extension_residues", U)
supply = synthesis(complex_gys1, 0.2 * U / T, source="Assume assembly balances loss at 1 U.")
loss = degradation(complex_gys1, 0.2 / T, source="Assume mean active lifetime 5 T.")
extension = GlycogenExtension(active=complex_gys1, donor=udp_glucose, residues=glycogen, released=udp)
parts: tuple[Component, ...] = (supply, loss, extension)
# Pulse is absent until specified. No estimate of total cellular glycogen.
start: dict[Stock, Quantity] = {complex_gys1: 1 * U, udp_glucose: 0 * U, glycogen: 0 * U}
