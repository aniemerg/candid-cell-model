"""One surface, its two sides, and the starting stocks."""

from cellmodel import Cell, amol, compose, run, s

from .pump import Pump, Return

cell = Cell("cell", source="Illustrative stocks. Only the named species and charge crossings.")
inside = cell.subject("inside", "side of the surface")
outside = cell.subject("outside", "side of the surface")
surface = cell.boundary("surface", inside=inside, outside=outside)  # positive direction outward

na_in = cell.stock(inside, "Na", amol, charge=+1)
na_out = cell.stock(outside, "Na", amol, charge=+1)
k_in = cell.stock(inside, "K", amol, charge=+1)
k_out = cell.stock(outside, "K", amol, charge=+1)
atp = cell.stock(inside, "ATP", amol)
water = cell.stock(inside, "water", amol)
adp = cell.stock(inside, "ADP", amol)
phosphate = cell.stock(inside, "phosphate", amol)
proton = cell.stock(inside, "proton", amol, charge=+1)

pump = Pump(
    na_inside=na_in,
    na_outside=na_out,
    k_inside=k_in,
    k_outside=k_out,
    atp=atp,
    water=water,
    adp=adp,
    phosphate=phosphate,
    proton=proton,
)
sodium_return = Return(na_inside=na_in, na_outside=na_out).named("return")

model = compose(cell, pump, sodium_return)

two_seconds = run(
    model,
    label="pump and return",
    until=2 * s,
    start={
        na_in: 30 * amol,
        na_out: 70 * amol,
        k_in: 60 * amol,
        k_out: 40 * amol,
        atp: 8 * amol,
        water: 100 * amol,
        adp: 0 * amol,
        phosphate: 0 * amol,
        proton: 0 * amol,
    },
)

# The electrical reader. Net positive charge carried outward, for each unit of each extent.
net_outward_charge = model.crossing_charge(surface)

no_capacity = two_seconds.with_parameters({pump.capacity: 0 * amol / s}, label="pump capacity zero")
