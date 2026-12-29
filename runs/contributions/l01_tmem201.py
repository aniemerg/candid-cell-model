"""Q5SNT2. Borrego-Pinto et al. 2012 found Samp1 in fibroblast
TAN lines associated with SUN2 and A-type lamins. PMID 35311970
supports endothelial LINC association. Model optional reinforcement
of completed double contacts. Count retained plus second for double
contacts, preserving both actin contributions, FHOD1, SYNE2G and the
lamin:SUN2 anchor. Use existing cytosol convention for envelope sets.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l12_syne2 import second
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LineRetention(Component):
    source = (
        "Assume Samp1 leaves before cable release or BROX extraction. "
        "This residence hypothesis does not imply direct BROX inhibition. "
        "Borrow NuclearCable 0.6/(U T) capture and 5 T dwell. Treat "
        "envelope Samp1 as closed over a short movement pulse. Hepatocyte "
        "copy counts do not specify active contacts in fibroblasts."
    )
    mobile: Stock = reads_amount(U)
    line: Stock = reads_amount(U)
    reinforced: Stock = reads_amount(U)
    on = parameter(0.6 / (U * T), nonnegative=True)
    off = parameter(0.2 / T, nonnegative=True)
    capture = cycle(rate=on * mobile * line,
                    per_cycle=[move(1, line, reinforced), spend(1, mobile)], publish_extent=True)
    release = cycle(rate=off * reinforced,
                    per_cycle=[move(1, reinforced, line), form(1, mobile)])


mobile = cell.stock(cytosol, "envelope_tmem201", U)
retained = cell.stock(cytosol, "tmem201_sun2_double_contact", U)
parts: tuple[Component, ...] = (LineRetention(mobile=mobile, line=second, reinforced=retained),)
start: dict[Stock, Quantity] = {mobile: 0 * U, retained: 0 * U}
