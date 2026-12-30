"""EAAT3 supplies reduced cysteine through a potassium-coupled transport cycle.

Resolve reduced L-cysteine in the LAT2 bath and the cytosolic CTH
product. It can feed glutathione synthesis without cystine reduction.
Use the available surface EAAT3 population. Count three sodium ions
and a proton inward, one potassium ion outward. Borrow 1.6/T turnover
and the sodium, potassium and proton scales from the glutamate route
in l08_eaat3. Ignore reversal and voltage feedback. The initial
uptake approximation does not identify cysteine affinity.
Assume a single saturating sodium response with midpoint 3 U.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1.6/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_cth import cysteine as cys_in
from runs.contributions.l08_eaat3 import carrier as enzyme
from runs.contributions.l08_lat2_gly import cys_o as cys_out
from runs.contributions.l10_mct1 import h_in
from runs.contributions.l10_mct1 import h_out
from runs.contributions.l10_nak import potassium_in as k_in
from runs.contributions.l10_nak import potassium_out as k_out
from runs.contributions.l10_nak import sodium_in as na_in
from runs.contributions.l10_nak import sodium_out as na_out
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion82559(Component):
    source = (
        "RHEA:82559. P43005, PMID 21123949. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Borrow ion and cargo scales from the paired routes. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    cys_out: Stock = reads_amount(U)
    na_out: Stock = reads_amount(U)
    h_out: Stock = reads_amount(U)
    k_in: Stock = reads_amount(U)
    cys_in: Stock = reads_amount(U)
    na_in: Stock = reads_amount(U)
    h_in: Stock = reads_amount(U)
    k_out: Stock = reads_amount(U)
    bound_82559: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(3.2 / T, nonnegative=True)
    turnover = parameter(1.6 / T, nonnegative=True)
    half_na_out = parameter(3 * U, within=(0.001, 1000))
    half_h_out = parameter(1 * U, within=(0.001, 1000))
    half_k_in = parameter(2 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * cys_out,
        per_cycle=[move(1, enzyme, bound_82559), spend(1, cys_out)],
    )
    release = cycle(
        rate=off * bound_82559,
        per_cycle=[move(1, bound_82559, enzyme), form(1, cys_out)],
    )
    convert = cycle(
        rate=turnover * bound_82559 * na_out / (half_na_out + na_out) * h_out / (half_h_out + h_out) * k_in / (half_k_in + k_in),
        per_cycle=[
            move(1, bound_82559, enzyme),
            spend(3, na_out),
            spend(1, h_out),
            spend(1, k_in),
            form(1, cys_in),
            form(3, na_in),
            form(1, h_in),
            form(1, k_out),
        ],
        publish_extent=True,
    )


bound_82559 = cell.stock(cytosol, "eaat3_cysteine_bound_cys_out_82559", U)
parts: tuple[Component, ...] = (
    Conversion82559(
        enzyme=enzyme, cys_out=cys_out, na_out=na_out,
        h_out=h_out, k_in=k_in, cys_in=cys_in, na_in=na_in, h_in=h_in, k_out=k_out, bound_82559=bound_82559,
    ).named("met_eaat3_cysteine_82559"),
    Access(pool=bound_82559, ceiling=5 / T).named("met_eaat3_cysteine_82559_bound_access"),
)
start: dict[Stock, Quantity] = {
    bound_82559: 0 * U,
}
