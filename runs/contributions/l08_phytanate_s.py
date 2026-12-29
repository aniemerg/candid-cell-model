"""MAR06779. Use the 3S pool assigned in l05_pristanal_r to
l06_phyh and the l10_pristanal branch. Borrow the 3R delivery
coefficients under dilute occupancy with both stereoisomers.
PII S0022227520409782 discusses FATP2 activation. Coupled
hydrolysis is a GEM assumption. Return the outer CoA and consume
a distinct local one before hydroxylation.

Compare HACL1 C1 output and 2S pristanate supply across PMP34
inputs at equal 3S acid. Each C20 entering PHYH requires two
ATP-to-AMP ligations, one on each side, plus one transport ATP.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_phyh import ester
from runs.contributions.l08_phytanate import PhytanateDelivery, er, px, abcd3, adp_c, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


acid = cell.stock(cytosol, "phytanate_3s", U)
outer = cell.stock(cytosol, "phytanoyl_coa_3s", U)
local = cell.stock(px.peroxisome, "phytanate_3s", U)
parts: tuple[Component, ...] = (
    er.MicrosomalLigation(active=er.active, acid=acid, coenzyme=er.coa, ester=outer,
                          atp=er.atp_c, amp=er.amp, ppi=er.ppi).named("outer_phytanate_3s"),
    PhytanateDelivery(carrier=abcd3, donor=outer, acid=local, free=er.coa, fuel=er.atp_c,
                      spent=adp_c, pi=phosphate_c).named("phytanate_3s_entry"),
    px.PristanateActivation(active=px.active, acid=local, coenzyme=px.coa, ester=ester,
                            atp=px.atp, amp=px.local_amp, ppi=px.ppi).named("local_phytanate_3s"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (acid, outer, local)}
