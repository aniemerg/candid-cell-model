"""Golgi PI4P can drive ER cholesterol export through the CERT scaffold.

Supply Golgi PI4P and active ARF1. Compare SOAT1 esterification and
SAC1 phosphate production with and without OSBP. Count cholesterol
across both membranes and include ER PI and liberated phosphate after
hydrolysis of transferred PI4P. No second SAC1 or OSBP inventory.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_sc5d import cholesterol
from runs.contributions.l05_orp6 import er_pi4p
from runs.contributions.l11_arf1 import active
from runs.contributions.l12_osbp import contact
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.contributions.l06_pip5k1c import pi4p as pip


class GolgiCountertransport(Component):
    source = (
        "P22059 RHEA:84179 PMID 24209621 reconstituted sterol/PI4P "
        "exchange, PMID 28978670 cellular cholesterol distribution. "
        "Borrow ORP6 equal effective areas and symmetric exchange, "
        "with the CERT 0.2/T transit scale at unit inputs. Assume "
        "fixed VAPA-OSBP over the pulse and ARF1-dependent contact "
        "availability as in CeramideDelivery. SAC1 supplies directionality."
    )
    scaffold: Stock = reads_amount(U)
    arf: Stock = reads_amount(U)
    er: Stock = reads_amount(U)
    golgi: Stock = reads_amount(U)
    er_pip: Stock = reads_amount(U)
    golgi_pip: Stock = reads_amount(U)
    exchange = parameter(0.2 / (U * U * U * T), nonnegative=True)
    outward = cycle(rate=exchange * scaffold * arf * er * golgi_pip,
                    per_cycle=[move(1, er, golgi), move(1, golgi_pip, er_pip)], publish_extent=True)
    inward = cycle(rate=exchange * scaffold * arf * golgi * er_pip,
                   per_cycle=[move(1, golgi, er), move(1, er_pip, golgi_pip)], publish_extent=True)


sterol = cell.stock(cytosol, "golgi_cholesterol", U)
route = GolgiCountertransport(scaffold=contact, arf=active, er=cholesterol, golgi=sterol,
                              er_pip=er_pi4p, golgi_pip=pip)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {sterol: 0 * U}
