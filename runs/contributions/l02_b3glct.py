"""One O-fucosylated TSR competes with UGGT2 clients for luminal glucose.

R03 Q6Y288 row 497473, IEA, RHEA:70543 and 70547. PMID 25544610
compares modification in secreted and ER substrates by mass spectrometry.
Select an already folded thrombospondin type 1 repeat bearing O-fucose.
Track its disaccharide without imposing a secretion requirement across
all clients. Luminal pools follow the l02_uggt2 cytosol index convention.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l02_uggt2 import donor, udp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TSRGlucosylation(Component):
    source = (
        "Q6Y288 GO:0160265. Assume the same effective low-load rate "
        "as UGGT2 at matching enzyme and site amounts. Cap joint use "
        "at the combined reference hazard for unit amounts. Recycle "
        "UDP only through the existing ENTPD5 route."
    )
    active: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    capacity = parameter(1 / T, nonnegative=True)
    access = share(sugar, capacity=capacity * sugar, grant=proportional)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    extend = cycle(
        rate=activity * active * sugar * acceptor,
        per_cycle=[spend(1, sugar), spend(1, acceptor), form(1, product), form(1, spent)],
        publish_extent=True,
    )


enzyme = cell.stock(cytosol, "er_luminal_b3glct", U)
acceptor = cell.stock(cytosol, "er_luminal_fucosyl_tsr", U)
product = cell.stock(cytosol, "er_luminal_glucosyl_fucosyl_tsr", U)
extension = TSRGlucosylation(active=enzyme, sugar=donor, acceptor=acceptor, product=product, spent=udp)
parts: tuple[Component, ...] = (
    extension,
    synthesis(enzyme, 0.2 * U / T, source="Balance delivery at the illustrative 1 U start."),
    degradation(enzyme, 0.2 / T, source="Borrow l02_uggt2 mean residence of 5 T."),
)
# At fixed luminal UDP-glucose and UGGT2 client pulses with no new import,
# compare adding TSR. Donor plus both product increments counts the pulse.
start: dict[Stock, Quantity] = {enzyme: 1 * U, acceptor: 0 * U, product: 0 * U}
