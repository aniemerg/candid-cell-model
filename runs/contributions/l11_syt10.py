"""Optional somatodendritic IGF1 vesicle pulse.

Seed loaded at 0.25 U in a compatible context. Compare binding at zero
and default via released and surface NSF demand. Each vesicle carries one
cargo unit and one sensor equivalent. Loaded + primed + delivered tracks
membrane and sensor, loaded + primed + released tracks IGF1, and primed
holds one exchangeable calcium equivalent until unbinding or fusion.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l11_exocyst import ready, cis
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Syt10Release(Component):
    source = (
        "R03 Q6XYQ8 rows 497363-7 exclude synaptic vesicle exocytosis and "
        "support Ca binding. PMID 21496647: mouse olfactory bulb neurons "
        "show calcium-dependent SYT10 secretion of somatodendritic IGF1. "
        "Borrow this ordering for a conditional human pulse. Assume one "
        "effective binding event, stable sensors and compatible surface "
        "SNARE capacity. Synthetic rates give half occupancy at 1 U free "
        "Ca without fusion and fusion on a 2 T scale at 0.25 U ready."
    )
    ca: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    cis: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    pairing = parameter(2 / (U * T), nonnegative=True)
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(primed, capacity=ceiling * primed, grant=proportional)
    bind = cycle(rate=binding * loaded * ca,
                 per_cycle=[move(1, loaded, primed), spend(1, ca)], publish_extent=True)
    unbind = cycle(rate=off * primed,
                   per_cycle=[move(1, primed, loaded), form(1, ca)], publish_extent=True)
    fuse = cycle(rate=pairing * primed * ready,
                 per_cycle=[move(1, primed, delivered), move(1, ready, cis),
                            form(1, released), form(1, ca)], publish_extent=True)


loaded = cell.stock(cytosol, "syt10_igf1_vesicles", U)
primed = cell.stock(cytosol, "ca_syt10_igf1_vesicles", U)
delivered = cell.stock(cytosol, "surface_syt10_membrane", U)
# As with sodium_out, index a finite external pool against the cell.
released = cell.stock(cytosol, "igf1_outside", U)
release = Syt10Release(ca=calcium, loaded=loaded, primed=primed, delivered=delivered,
                       released=released, ready=ready, cis=cis)
parts: tuple[Component, ...] = (release,)
start: dict[Stock, Quantity] = {loaded: 0 * U, primed: 0 * U, delivered: 0 * U, released: 0 * U}
