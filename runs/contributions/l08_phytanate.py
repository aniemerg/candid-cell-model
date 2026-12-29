"""MAR03481. Two local FATP2a cohorts act on a free 3R pulse.
J Lipid Res PII S0022227520409782 summarizes evidence for SLC27A2
phytanate activation. Assume access at both sites. Select GEM
hydrolysis with cytosolic CoA release for this substrate, leaving
the THCA net ester approximation separate. No CoA cotransport.

With constant ABCD3 compare 3R PHYH use and PMP34 exchange while
varying local FATP2a. Track C20 through hydroxylation then C19
and formyl-CoA. Ligation consumes one ATP to AMP plus PPi on each
side. The carrier uses one further cytosolic ATP to ADP plus Pi.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions import l05_fatp2 as er, l06_px_fatp2 as px
from runs.contributions.l05_pristanal_r import ester
from runs.contributions.l06_thca_entry import abcd3, adp_c, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PhytanateDelivery(Component):
    source = (
        "Use assembled ABCD3 in dilute competition, borrowing THCA "
        "1/(U² T) rate. Assume hydrolysis and transport coupled per "
        "GEM, without inferring microscopic steps. Buffer H+ and water."
    )
    carrier: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    fuel: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    entry = cycle(rate=activity * carrier * donor * fuel,
                  per_cycle=[move(1, donor, acid), form(1, free),
                             move(1, fuel, spent), form(1, pi)], publish_extent=True)


acid = cell.stock(cytosol, "phytanate_3r", U)
outer = cell.stock(cytosol, "phytanoyl_coa_3r", U)
local = cell.stock(px.peroxisome, "phytanate_3r", U)
parts: tuple[Component, ...] = (
    er.MicrosomalLigation(active=er.active, acid=acid, coenzyme=er.coa, ester=outer,
                          atp=er.atp_c, amp=er.amp, ppi=er.ppi).named("outer_phytanate_3r"),
    PhytanateDelivery(carrier=abcd3, donor=outer, acid=local, free=er.coa, fuel=er.atp_c,
                      spent=adp_c, pi=phosphate_c),
    px.PristanateActivation(active=px.active, acid=local, coenzyme=px.coa, ester=ester,
                            atp=px.atp, amp=px.local_amp, ppi=px.ppi).named("local_phytanate_3r"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (acid, outer, local)}
