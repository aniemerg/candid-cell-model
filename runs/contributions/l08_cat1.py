"""SLC7A1 on a cell with finite extracellular L-arginine.

P30825, RHEA:32143 and PMID 9174363, hCAT-1 transport. Use apparent
Km 0.11 mM and the CASTOR1 scale 100 micromolar/U on both sides,
hence 1.1 U. Do not substitute the lysine constant. Follow changes in
free GATOR2 and arginase extent at matched positive bath and different
surface transporter amounts. No competing cations in this pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l06_arg1 import arginine
from runs.contributions.l08_glut1 import downhill
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


def cat_flux(half: Quantity, name: str, carrier: Stock, outside: Stock) -> Component:
    class CatFlux(Component):
        source = (
            "Assume zero voltage, equal reference volumes, symmetric net "
            "transport and buffered countercharge. Neglect trans-stimulation. "
            "Choose maximum 1 U/T at unit carrier like illustrative GLUT1. "
            "Net entry and exit remain mutually exclusive."
        )
        surface: Stock = reads_amount(U)
        bath: Stock = reads_amount(U)
        arg: Stock = reads_amount(U)
        km = parameter(half, within=(0.001, 1000))
        activity = parameter(1 / T, nonnegative=True)
        _scale = activity * surface / (km + bath + arg)
        uptake = flow(source=bath, target=arg, rate=_scale * downhill.of(bath, arg), publish_total=True)
        efflux = flow(source=arg, target=bath, rate=_scale * downhill.of(arg, bath), publish_total=True)

    return CatFlux(surface=carrier, bath=outside, arg=arginine).named(name)


surface = cell.stock(cytosol, "active_surface_slc7a1", U)
bath = cell.stock(cytosol, "arginine_outside", U)
route = cat_flux(1.1 * U, "catoneflux", surface, bath)
supply = synthesis(surface, 0 * U / T, source="Optional surface pulse.")
loss = degradation(surface, 0.1 / T, source="Borrow illustrative GLUT1 lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
# Uptake less efflux equals depletion of the initial bath.
start: dict[Stock, Quantity] = {surface: 0 * U, bath: 0 * U}
