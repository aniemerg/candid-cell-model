"""Short extracellular T4 pulse with competing UDP-glucuronate demand.

MAR04880. PMC1652819 supports luminal UDP-glucuronate use.
Replace the former immediate donor access with l02_slc35d1
transport. Use l02_uggt2 ENTPD5 for lumen UDP recycling.
Assume rapid T4 access and product return to the cytosol.
With SLC35D1 present, compare DIO3 substrate with and without
an initial ER UMP pulse. Every net donor import returns one
cytosolic UMP and each conjugation releases one luminal UDP.

Q9Y2C5 rows 769339-40. PMID 34937426 found about fourfold T4 uptake
over control in SLC17A4-expressing COS-1 cells, independent of Na and Cl.
Use the initial inward phase at fixed pH. No phosphate cotransport assumed.
Omit later efflux and plasma binding. The bath holds accessible T4 only.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l01_dio3 import t4 as inside
from runs.contributions.l01_has1 import uronate
from runs.contributions.l02_uggt2 import udp
from runs.contributions import l02_slc35d1 as transport
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Thyroxine(Component):
    source = (
        "PMID 17908920, recombinant UGTs and human liver microsomes implicate "
        "UGT1A1 and UGT1A3. Represent one active UGT1A3 route, not all hepatic "
        "clearance. Resolve luminal donor and UDP, counting ER membrane "
        "enzyme on cytosolic handles. Coexpression with HAS1 is hypothetical."
    )
    surface: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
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
    # precursor shares the allocation published by l01_has1.
    # Complete the opposing MAR04880 limb. Mirror l02_slc35d1's
    # 1 U apparent GlcA scale, assuming independent face occupancy
    # in the dilute UMP limit and negligible competing ER sugars.
    carrier: Stock = reads_amount(U)
    cyt_ump: Stock = reads_amount(U)
    er_ump: Stock = reads_amount(U)
    reverse_rate = parameter(2 / (U * T), nonnegative=True)
    return_donor = cycle(
        rate=reverse_rate * carrier * cyt_ump * donor / (1 * U + donor),
        per_cycle=[move(1, donor, precursor), move(1, cyt_ump, er_ump)],
        publish_extent=True,
    )
    conjugate = cycle(rate=activity * enzyme * donor * inside,
                      per_cycle=[spend(1, donor), spend(1, inside), form(1, udp), form(1, product)],
                      publish_extent=True)


surface = cell.stock(cytosol, "surface_slc17a4", U)
outside = cell.stock(cytosol, "thyroxine_outside", U)
ugt = cell.stock(cytosol, "er_active_ugt1a3", U)
product = cell.stock(cytosol, "thyroxine_glucuronide", U)
route = Thyroxine(surface=surface, outside=outside, inside=inside, enzyme=ugt,
                  precursor=uronate, donor=transport.lumen, udp=udp, product=product,
                  carrier=transport.active, cyt_ump=transport.ump, er_ump=transport.ump_er)
parts: tuple[Component, ...] = (route, *(
    process for protein in (surface, ugt) for process in (
        synthesis(protein, 0.1 * U / T, source="Assume balanced supply at unit activity stock."),
        degradation(protein, 0.1 / T, source="Use the illustrative HAS1 lifetime of 10 T."),
    )
))
# Supply T4, uronate, carrier and ER UMP explicitly. Outside + inside + product tracks T4.
start: dict[Stock, Quantity] = {
    surface: 1 * U, ugt: 1 * U, outside: 0 * U, product: 0 * U,
}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=surface).named("bl_l08_thyroxine_surface_access"),
)
