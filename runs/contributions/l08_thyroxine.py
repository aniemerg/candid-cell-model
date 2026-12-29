"""Short extracellular T4 pulse with competing UDP-glucuronate demand.

Q9Y2C5 rows 769339-40. PMID 34937426 found about fourfold T4 uptake
over control in SLC17A4-expressing COS-1 cells, independent of Na and Cl.
Use the initial inward phase at fixed pH. No phosphate cotransport assumed.
Omit later efflux and plasma binding. The bath holds accessible T4 only.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_has1 import uronate
from runs.contributions.l02_glycan import udp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Thyroxine(Component):
    source = (
        "PMID 17908920, recombinant UGTs and human liver microsomes implicate "
        "UGT1A1 and UGT1A3. Represent one active UGT1A3 route, not all hepatic "
        "clearance. Assume rapid ER access and UDP return, counting ER membrane "
        "enzyme on cytosolic handles. Coexpression with HAS1 is hypothetical."
    )
    surface: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    udp: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    # At 1 U transporter the initial rate is four times the assumed
    # background 0.1/T. Use unsaturated kinetics for this dilute pulse.
    basal = parameter(0.1 / T, nonnegative=True)
    transport = parameter(0.3 / (U * T), nonnegative=True)
    uptake = flow(source=outside, target=inside, rate=(basal + transport * surface) * outside,
                  publish_total=True)
    # Match the HAS1 synthetic rate at unit inputs under a shared 1/T cap.
    activity = parameter(1 / (U * U * T), nonnegative=True)
    ceiling = parameter(1 / T, nonnegative=True)
    allocation = share(donor, capacity=ceiling * donor, grant=proportional)
    conjugate = cycle(rate=activity * enzyme * donor * inside,
                      per_cycle=[spend(1, donor), spend(1, inside), form(1, udp), form(1, product)],
                      publish_extent=True)


surface = cell.stock(cytosol, "surface_slc17a4", U)
outside = cell.stock(cytosol, "thyroxine_outside", U)
inside = cell.stock(cytosol, "thyroxine", U)
ugt = cell.stock(cytosol, "er_active_ugt1a3", U)
product = cell.stock(cytosol, "thyroxine_glucuronide", U)
route = Thyroxine(surface=surface, outside=outside, inside=inside, enzyme=ugt,
                  donor=uronate, udp=udp, product=product)
parts: tuple[Component, ...] = (route, *(
    process for protein in (surface, ugt) for process in (
        synthesis(protein, 0.1 * U / T, source="Assume balanced supply at unit activity stock."),
        degradation(protein, 0.1 / T, source="Use the illustrative HAS1 lifetime of 10 T."),
    )
))
# Supply T4 and uronate pulses explicitly. Outside + inside + product tracks T4.
start: dict[Stock, Quantity] = {
    surface: 1 * U, ugt: 1 * U, outside: 0 * U, inside: 0 * U, product: 0 * U,
}
