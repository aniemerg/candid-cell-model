"""P12270, PMID 20133940. Human mitotic TPR associates with
dynein and dynactin and supports recruitment of checkpoint proteins
to the motor. Model a mobile post-envelope-breakdown TPR pulse in
place of nuclear basket input. Draw detached MAD1–MAD2 sites from
l08_knl_mad rather than initiating a second template supply.

Compare BUB1 capture and astral motor availability at equal total
template across TPR inputs. Bound and loaded hold one template
and TPR each. Loaded also retains dynein and intact dynactin with
both DCTN1 chains. Hepatocyte turnover does not time mitotic visits.
No inference of directed transport or specific destination.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, spend, form, parameter, reads_amount
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l08_knl_mad import core
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_dynactin import dynein, dynactin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TemplateContact(BAF45Binding):
    source = (
        "Assume one TPR unit per undocked template, temporarily "
        "unavailable to BUB1. Borrow BUB1 1/(U T) capture and "
        "2 T residence without asserting direct site competition."
    )


class CheckpointMotor(Component):
    source = (
        "Assume cooperative contact of one dynein and dynactin per "
        "TPR unit with other adaptors permissive. Match astral "
        "capture 1 T unit encounter and 2 T residence."
    )
    complex_: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    on = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    recruit = cycle(rate=on * complex_ * motor * scaffold, publish_extent=True,
                    per_cycle=[move(1, complex_, occupied), spend(1, motor), spend(1, scaffold)])
    release = cycle(rate=off * occupied,
                    per_cycle=[move(1, occupied, complex_), form(1, motor), form(1, scaffold)])


mobile, bound, loaded = states = tuple(cell.stock(cytosol, name, U) for name in (
    "mitotic_mobile_tpr", "tpr_mad1_closed_mad2", "tpr_mad1_mad2_dynein_dynactin",
))
parts: tuple[Component, ...] = (
    TemplateContact(scaffold=mobile, partner=core, assembled=bound),
    CheckpointMotor(complex_=bound, motor=dynein, scaffold=dynactin, occupied=loaded),
    Access(pool=core).named("undocked_mad_template_access"),
    Access(pool=bound).named("mitotic_tpr_template_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
