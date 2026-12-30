"""Apical SLC17A4 can remove cytosolic urate through a finite outward route.

GO:0015143 supports urate transport by this carrier. Assign an
initial outward interval only, under fixed permissive voltage and
chloride. The sodium-dependent phosphate annotation does not specify
a sodium cost for urate. Keep this arm independent of phosphate
movement. Share the SLC17A4 protein with thyroxine transport.
Its occupancy can limit both routes. Assume the extracellular urate
aliquot is intestinal in this comparison. No serial flux between
the intestine and kidney or obligate coexpression of apical carriers
is implied. The intracellular urate can also reach other exporters.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_thyroxine import surface as enzyme
from runs.contributions.l11_urat1 import urate
from runs.contributions.l11_urat1 import urate_o as external
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion15143(Component):
    source = (
        "GO:0015143. Q9Y2C5, PMID 22460716, IDA. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    urate: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    bound_15143: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * urate,
        per_cycle=[move(1, enzyme, bound_15143), spend(1, urate)],
    )
    release = cycle(
        rate=off * bound_15143,
        per_cycle=[move(1, bound_15143, enzyme), form(1, urate)],
    )
    convert = cycle(
        rate=turnover * bound_15143,
        per_cycle=[
            move(1, bound_15143, enzyme),
            form(1, external),
        ],
        publish_extent=True,
    )


bound_15143 = cell.stock(cytosol, "slc17a4_urate_bound_urate_15143", U)
parts: tuple[Component, ...] = (
    Conversion15143(
        enzyme=enzyme, urate=urate, external=external,
        bound_15143=bound_15143,
    ).named("met_slc17a4_urate_15143"),
    Access(pool=bound_15143, ceiling=4 / T).named("met_slc17a4_urate_15143_bound_access"),
)
start: dict[Stock, Quantity] = {
    bound_15143: 0 * U,
}
