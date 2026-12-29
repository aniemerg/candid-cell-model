"""Which incoming U6 molecules carry m2G before particle assembly?

Q9BTF0 GO:0160230 IDA 652190, nuclear localization IDA 652195.
Human-cell and purified-complex work (NAR 52:3291, 2024,
https://academic.oup.com/nar/article/52/6/3291/7504875) motivates intact
THUMPD2–TRMT112 and a single U6 m2G72 site. Exclude U6atac. Restrict
modification to a small incoming pulse before joining the pre-existing
U6 inventory. This timing is hypothetical. Do not infer that absence
of the mark blocks all splicing or changes particle assembly kinetics.

At 1 U active complex and 4 U nuclear SAM choose matching rates of 1/T
for modification and entry without modification. Both routes add to
l04_u46.u6 with implicit packaging partners. Mark identity is pooled
after entry. Count marked arrivals by marked_entry.total. One SAM spent
per transfer, one SAH formed, protons buffered. All scales illustrative.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions import l04_u46 as particles, l07_kmt2a as donor
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class U6Modification(Component):
    source = "Q9BTF0. Assume a common 2/T processing ceiling for the incoming cohort."
    enzyme: Stock = reads_amount(U)
    sam: Stock = reads_amount(U)
    sah: Stock = reads_amount(U)
    incoming: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    packaging = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(incoming, capacity=ceiling * incoming, grant=proportional)
    modify = cycle(
        rate=activity * enzyme * sam * incoming,
        per_cycle=[spend(1, sam), spend(1, incoming), form(1, sah), form(1, marked)],
        publish_extent=True,
    )
    plain_entry = flow(
        source=incoming, target=particle, rate=packaging * incoming, publish_total=True,
    )
    marked_entry = flow(
        source=marked, target=particle, rate=packaging * marked, publish_total=True,
    )


active = cell.stock(nucleus, "active_thumpd2_trmt112", U)
incoming = cell.stock(nucleus, "incoming_u6", U)
marked = cell.stock(nucleus, "incoming_u6_m2g", U)
processing = U6Modification(
    enzyme=active, sam=donor.sam, sah=donor.sah, incoming=incoming, marked=marked, particle=particles.u6,
)
parts: tuple[Component, ...] = (
    processing,
    synthesis(active, 0.1 * U / T, source="Assume balanced entry of active nuclear complexes."),
    degradation(active, 0.1 / T, source="Assume turnover tenfold slower than packaging."),
)
# Pulse size one tenth of the existing free U6 starting cohort.
start: dict[Stock, Quantity] = {active: 1 * U, incoming: 0.1 * U, marked: 0 * U}
