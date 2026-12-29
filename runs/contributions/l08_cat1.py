"""SLC7A1 on a cell with finite extracellular L-arginine.

P30825, RHEA:32143 and PMID 9174363, hCAT-1 transport. Use apparent
Km 0.11 mM and the CASTOR1 scale 100 micromolar/U on both sides,
hence 1.1 U. Do not substitute the lysine constant. Follow changes in
free GATOR2 and arginase extent at matched positive bath and different
surface transporter amounts. MAR05071 adds L-lysine
as a competitor (P30825 substrate specificity). Follow KARS1 and
ARG1 as BTD supplies exterior lysine. Track each amino acid across
both sides and omit the apical rBAT cohort for this comparison.
MAR05094 and P30825 substrate list add ornithine. Compare GATOR2
and lysine delivery during an ORC1 substrate pulse. Assume ornithine
midpoint twice that of arginine by analogy to the relative CAT3
affinities in l08_cat3. Count each amino acid separately.
Use a nonhepatic cohort and avoid assigning liver copy numbers.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l03_btd import lysine as lys_out
from runs.contributions.l03_slc25a29 import lys_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l06_arg1 import arginine, ornithine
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


class CatOne(Component):
    source = (
        "Match the zero-voltage CAT model with competing binding, "
        "equal effective volumes and turnover. Use arginine-like "
        "1.1 U lysine midpoint as a sensitivity assumption only."
    )
    surface: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    arg: Stock = reads_amount(U)
    li: Stock = reads_amount(U)
    lo: Stock = reads_amount(U)
    km = parameter(1.1 * U, within=(0.001, 1000))
    oi: Stock = reads_amount(U)
    oo: Stock = reads_amount(U)
    ko = parameter(2.2 * U, within=(0.001, 1000))
    kl = parameter(1.1 * U, within=(0.001, 1000))
    activity = parameter(1 / T, nonnegative=True)
    _rate = activity * surface / (1 + (bath + arg) / km + (li + lo) / kl + (oi + oo) / ko)
    orn_in = flow(source=oo, target=oi, rate=_rate / ko * downhill.of(oo, oi), publish_total=True)
    orn_out = flow(source=oi, target=oo, rate=_rate / ko * downhill.of(oi, oo), publish_total=True)
    uptake = flow(source=bath, target=arg, rate=_rate / km * downhill.of(bath, arg), publish_total=True)
    efflux = flow(source=arg, target=bath, rate=_rate / km * downhill.of(arg, bath), publish_total=True)
    lys_in = flow(source=lo, target=li, rate=_rate / kl * downhill.of(lo, li), publish_total=True)
    lys_out = flow(source=li, target=lo, rate=_rate / kl * downhill.of(li, lo), publish_total=True)


surface = cell.stock(cytosol, "active_surface_slc7a1", U)
bath = cell.stock(cytosol, "arginine_outside", U)
orn_outside = cell.stock(cytosol, "ornithine_outside", U)
route = CatOne(surface=surface, bath=bath, arg=arginine, li=lys_c, lo=lys_out,
               oi=ornithine, oo=orn_outside).named("catoneflux")
supply = synthesis(surface, 0 * U / T, source="Optional surface pulse.")
loss = degradation(surface, 0.1 / T, source="Borrow illustrative GLUT1 lifetime.")
parts: tuple[Component, ...] = (
    route, supply, loss, Access(pool=lys_out).named("bath_lysine_access"),
    # The b(0,+) exchange in l08b_rbat_cationic draws the arginine bath
    # as well, so it needs the policy its sibling baths already have.
    Access(pool=bath).named("bath_arginine_access"),
    Access(pool=orn_outside).named("bath_ornithine_access"),
)
# Uptake less efflux equals depletion of the initial bath.
start: dict[Stock, Quantity] = {surface: 0 * U, bath: 0 * U, orn_outside: 0 * U}
