"""Optional glial contact with a finite neighboring potassium inventory.

As in l10_nak, index the external pool on the cytosol interface. This
one represents adjacent cytoplasm, separate from extracellular potassium.
Supply two matching hemichannel cohorts and vary partner K relative to
potassium_in. Junctional transfer conserves their sum. Include extracellular
K for the pump and cotransporter balance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend, when
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import potassium_in
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GlialContact(Component):
    source = (
        "Q5T442 472186 (IMP). PMC3022368 reports heterotypic connexin "
        "coupling in cell assays. Select Cx47-Cx43, one preassembled "
        "hemichannel per side. Assume an open contact during docking, "
        "with nonselective current represented by a K component only. "
        "Equal effective volumes, negligible transjunctional voltage and "
        "buffered counterions. No conversion of conductance to permeability."
    )
    cx47: Stock = reads_amount(U)
    cx43: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    # Unit-input docking on 1 T scale and one pulse-length residence.
    # With one unit of junctions alone, K difference decays in 1 T.
    docking = parameter(1 / (U * T), nonnegative=True)
    departure = parameter(0.25 / T, nonnegative=True)
    transfer = parameter(0.5 / (U * T), nonnegative=True)
    pair = cycle(
        rate=docking * cx47 * cx43,
        per_cycle=[spend(1, cx47), spend(1, cx43), form(1, joined)],
    )
    separate = cycle(
        rate=departure * joined,
        per_cycle=[spend(1, joined), form(1, cx47), form(1, cx43)],
    )
    outward = flow(
        source=local, target=partner, rate=when(local > partner, transfer * joined * (local - partner)),
        publish_total=True,
    )
    inward = flow(
        source=partner, target=local, rate=when(partner > local, transfer * joined * (partner - local)),
        publish_total=True,
    )


cx47 = cell.stock(cytosol, "surface_cx47_hexamers", U)
cx43 = cell.stock(cytosol, "neighbor_cx43_hexamers", U)
joined = cell.stock(cytosol, "cx47_cx43_junctions", U)
partner = cell.stock(cytosol, "neighbor_potassium", U)
contact = GlialContact(cx47=cx47, cx43=cx43, joined=joined, local=potassium_in, partner=partner)
parts: tuple[Component, ...] = (
    contact,
    # This contact and the Cx40 junction of l12b_gja5 both draw on the one
    # adjacent cytoplasmic potassium pool, which carried no allocation policy.
    # Add the one policy here, in the owner's file, at the usual two uses per T.
    Access(pool=partner).named("neighbor_potassium_access"),
)
# No added contact. Equal initial amounts at the reference 2 U K.
start: dict[Stock, Quantity] = {cx47: 0 * U, cx43: 0 * U, joined: 0 * U, partner: 2 * U}
