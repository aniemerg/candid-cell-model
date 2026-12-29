"""PMID 26464324 reports distinct RS1-sensitive exocytosis routes
for SGLT1 and CNT1 and glucose relief of SGLT1 inhibition. Borrow
the direction from transporter expression experiments and intestinal
observations. Represent two supplied activity cohorts of Golgi RS1
without assigning precise phosphosites or interconversion kinetics.
Assume rapid equilibrium of the inhibitory machinery with cytosolic
glucose and no direct transporter binding or RS1 consumption.

In the epithelial context move carrier pulses from surface into Golgi.
Compare equal total active RS1 split differently between routes.
Follow surface appearance and sodium competition at matched glucose
and uridine inputs. Count carrier in reserve, surface and original
surface loss. Leave synthesis off during this redistribution. Existing
carriers move two Na per glucose and one Na per uridine.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l08_cnt1 as cnt, l10_sglt1 as sg
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RS1Dispatch(Component):
    source = (
        "Assume 2 T unobstructed Golgi transit as in l11_copii, "
        "1 U half inhibition and 1 U glucose half relief of active "
        "SGLT1-directed RS1. Illustrative, no fitted concentrations."
    )
    sugar_reg: Stock = reads_amount(U)
    base_reg: Stock = reads_amount(U)
    glucose: Stock = reads_amount(U)
    sugar_store: Stock = reads_amount(U)
    base_store: Stock = reads_amount(U)
    sugar_surface: Stock = reads_amount(U)
    base_surface: Stock = reads_amount(U)
    transit = parameter(0.5 / T, nonnegative=True)
    _effective = sugar_reg * (1 * U) / (1 * U + glucose)
    sugar = flow(source=sugar_store, target=sugar_surface,
                 rate=transit * sugar_store * (1 * U) / (1 * U + _effective), publish_total=True)
    nucleoside = flow(source=base_store, target=base_surface,
                      rate=transit * base_store * (1 * U) / (1 * U + base_reg), publish_total=True)


sugar, base, first, second = states = tuple(cell.stock(cytosol, k, U) for k in (
    "golgi_rs1_sglt1_activity", "golgi_rs1_cnt1_activity", "golgi_sglt1", "golgi_cnt1",
))
parts: tuple[Component, ...] = (
    RS1Dispatch(sugar_reg=sugar, base_reg=base, glucose=sg.glucose,
                sugar_store=first, base_store=second, sugar_surface=sg.active, base_surface=cnt.active),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
