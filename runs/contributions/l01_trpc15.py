"""Optional TRPC1/C5 conductance pulse at the shared surface.

Compare sodium entry and l10_nak.pump.transport.extent alongside calcium
entry. Each inward flow transfers one ion equivalent from its own finite bath.
Assume a maintained inward electrical drive over the pulse. No voltage,
counterion balance or absolute current is inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l10_nak import IonAccess, sodium_in, sodium_out
from runs.contributions.l11_pkd1l3 import bath
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TrpcPulse(Component):
    source = (
        "R03 CPX-25765 Description (paralogy). DOI 10.1038/s41467-025-67024-9 "
        "human heteromer cryo-EM motivates tracking whole tetramers. "
        "PMID 22157757 supports reduced calcium permeation with TRPC1. "
        "Separate permeant species, no fixed cotransport ratio. Pool "
        "desensitization into first-order loss of conductance."
    )
    conducting: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    na_bath: Stock = reads_amount(U)
    ca_bath: Stock = reads_amount(U)
    na: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    # At 1 U channels and 3 U outside Na, match the 0.45 U/T reference
    # Na export of l10_nak. Use the same effective coefficient for Ca
    # as a neutral assumption, below l11_pkd1l3. These are amount laws,
    # not bi-ionic permeability ratios. Assume one T mean pulse duration.
    sodium = parameter(0.15 / (U * T), nonnegative=True)
    calcium = parameter(0.15 / (U * T), nonnegative=True)
    closing = parameter(1 / T, nonnegative=True)
    admit_na = flow(source=na_bath, target=na, rate=sodium * conducting * na_bath, publish_total=True)
    admit_ca = flow(source=ca_bath, target=ca, rate=calcium * conducting * ca_bath, publish_total=True)
    close = flow(source=conducting, target=closed, rate=closing * conducting)


opened = cell.stock(cytosol, "trpc1_c5_conducting", U)
closed = cell.stock(cytosol, "trpc1_c5_desensitized", U)
pulse = TrpcPulse(
    conducting=opened, closed=closed, na_bath=sodium_out, ca_bath=bath, na=sodium_in, ca=calcium,
)
access = IonAccess(ion=bath).named("external_calcium_access")
parts: tuple[Component, ...] = (pulse, access)
# No pulse by default. Neglect channel replacement during a single opening.
start: dict[Stock, Quantity] = {opened: 0 * U, closed: 0 * U}
