"""Extracellular biotinidase recovers free biotin from biotin amide.

Follow the outside-label convention of l03_btd. One amide yields
one extracellular biotin for SMVT transport and one ammonium ion in
the same external pool as LOXL2 turnover. The leaving group differs
from the lysine released by cleavage of biocytin. Both reactions
compete for secreted enzyme. Neither sodium nor a cytosolic biotin
molecule enters the reaction before transport.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_btd import active as enzyme
from runs.contributions.l03_btd import outside as biotin
from runs.contributions.l06_loxl2 import ammonium
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion13081(Component):
    source = (
        "RHEA:13081. P43251, PMIDs 9099842 and 9654207. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    amide: Stock = reads_amount(U)
    biotin: Stock = reads_amount(U)
    ammonium: Stock = reads_amount(U)
    bound_13081: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * amide,
        per_cycle=[move(1, enzyme, bound_13081), spend(1, amide)],
    )
    release = cycle(
        rate=off * bound_13081,
        per_cycle=[move(1, bound_13081, enzyme), form(1, amide)],
    )
    convert = cycle(
        rate=turnover * bound_13081,
        per_cycle=[
            move(1, bound_13081, enzyme),
            form(1, biotin),
            form(1, ammonium),
        ],
        publish_extent=True,
    )


amide = cell.stock(cytosol, "outside_biotin_amide", U)
bound_13081 = cell.stock(cytosol, "outside_btd_amide_bound_amide_13081", U)
parts: tuple[Component, ...] = (
    Conversion13081(
        enzyme=enzyme, amide=amide, biotin=biotin,
        ammonium=ammonium, bound_13081=bound_13081,
    ).named("met_btd_amide_13081"),
    Access(pool=bound_13081, ceiling=4 / T).named("met_btd_amide_13081_bound_access"),
)
start: dict[Stock, Quantity] = {
    amide: 0 * U,
    bound_13081: 0 * U,
}
