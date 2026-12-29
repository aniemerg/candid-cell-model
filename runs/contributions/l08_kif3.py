"""Bidirectional positioning of late endosomes, independent of cargo sorting.

R03 CPX-3138 Description, roster O15066(1) and Q9Y496(1), GO:0072383.
The dimer's existence without KAP3 in vivo is uncertain. PMID 16262723
implicates both KIF3A and KAP3 in late endosome/lysosome positioning in
nonpigmented cells, without detectable disruption of conventional uptake.
Count assembled KIF3AB with KAP3 available. Leave early uptake independent.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l11_dynactin as dy
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Positioning(Component):
    source = (
        "PMID 16262723. Assume radial tracks, two positions and rapid exchange "
        "of cargo. Borrow the effective motor law and pooled one ATP equivalent "
        "per trip from l11_dynactin. Use its activated dynein as a proxy for "
        "inward transport capacity, without assigning a specific adaptor to "
        "late endosomes. No simultaneous tug or change in membrane amount."
    )
    outward_motor: Stock = reads_amount(U)
    inward_motor: Stock = reads_amount(U)
    central: Stock = reads_amount(U)
    peripheral: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    outward = parameter(1 / (U * U * T), nonnegative=True)
    inward = parameter(1 / (U * U * T), nonnegative=True)
    plus = cycle(
        rate=outward * outward_motor * central * atp,
        per_cycle=[spend(1, central), spend(1, atp), form(1, peripheral), form(1, adp)],
        publish_extent=True,
    )
    minus = cycle(
        rate=inward * inward_motor * peripheral * atp,
        per_cycle=[spend(1, peripheral), spend(1, atp), form(1, central), form(1, adp)],
        publish_extent=True,
    )


motor = cell.stock(cytosol, "active_kif3ab_kap3", U)
central = cell.stock(cytosol, "central_late_endosomes", U)
peripheral = cell.stock(cytosol, "peripheral_late_endosomes", U)
motion = Positioning(
    outward_motor=motor, inward_motor=dy.active, central=central, peripheral=peripheral,
    atp=atp_c, adp=adp_c,
)
# Assumed 50 T residence longer than the 4 T observation, motivated by
# slow inhibition in PMID 16262723. Match supply to loss at 0.25 U, chosen
# close to the modeled steady dynein complex abundance for comparable loads.
supply = synthesis(motor, 0.005 * U / T, source="Illustrative net delivery of active complexes.")
loss = degradation(motor, 0.02 / T, source="Slow effective motor retirement, illustrative.")
parts: tuple[Component, ...] = (
    motion, supply, loss,
    # Loss here, FLCN transport (l01_flcn_kif3) and dynactin pairing (l01b_dctn1_kif3a) draw on the motor.
    Access(pool=motor).named("active_kif3_access"),
    # Runs here, BLOC-3 assisted runs (l09_bloc3_lysosome_motion) and l11_clcn6 meet at this pool.
    Access(pool=central).named("l09_central_late_endosome_access"),
)
# Track a synthetic positional pulse, separate from membrane cargo counts.
start: dict[Stock, Quantity] = {motor: 0.25 * U, central: 1 * U, peripheral: 0 * U}
