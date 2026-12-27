"""Change only the load."""

from cellmodel import Cell, T, compose, nothing, run

from .transport import L, Transport, force

cell = Cell("track", source="One axis in a common cell frame.")
cargo = cell.subject("cargo", "moving object")
receiver = cell.subject("receiver", "waiting receiver")

transport = Transport(cargo=cargo, receiver=receiver)

light_load = run(
    compose(cell, transport),
    label="load 1",
    until=5 * T,
    start={transport.position: 0 * L, transport.moving: True, transport.holder: nothing},
)
heavy_load = light_load.with_parameters({transport.load: 3 * force}, label="load 3")
