"""Uptake-competent EAAT5 imports either aspartate enantiomer.

Use the D- and L-aspartate pools already available to EAAT3.
The L form reaches the cytosolic asparaginase product pool. D
remains separate. Occupancy withdraws EAAT5 from glutamate uptake
and from activation of the distinct chloride-conducting state.
No chloride moves with aspartate. Count three sodium and one proton
inward against one potassium outward. Borrow 0.16/T turnover and
ion scales from l08_eaat5. Omit voltage and reverse transport.
Assume a single saturating sodium response with midpoint 3 U.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 0.16/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_aspg import asp as lasp_in
from runs.contributions.l08_eaat3_asp import d_in as dasp_in
from runs.contributions.l08_eaat3_asp import d_out as dasp_out
from runs.contributions.l08_eaat3_asp import outside as lasp_out
from runs.contributions.l08_eaat5 import carrier as enzyme
from runs.contributions.l10_mct1 import h_in
from runs.contributions.l10_mct1 import h_out
from runs.contributions.l10_nak import potassium_in as k_in
from runs.contributions.l10_nak import potassium_out as k_out
from runs.contributions.l10_nak import sodium_in as na_in
from runs.contributions.l10_nak import sodium_out as na_out
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion70851(Component):
    source = (
        "RHEA:70851. O00341, PMID 9108121. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Borrow ion and cargo scales from the paired routes. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    lasp_out: Stock = reads_amount(U)
    na_out: Stock = reads_amount(U)
    h_out: Stock = reads_amount(U)
    k_in: Stock = reads_amount(U)
    lasp_in: Stock = reads_amount(U)
    na_in: Stock = reads_amount(U)
    h_in: Stock = reads_amount(U)
    k_out: Stock = reads_amount(U)
    bound_70851: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(0.16 / T, nonnegative=True)
    turnover = parameter(0.16 / T, nonnegative=True)
    half_na_out = parameter(3 * U, within=(0.001, 1000))
    half_h_out = parameter(1 * U, within=(0.001, 1000))
    half_k_in = parameter(2 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * lasp_out,
        per_cycle=[move(1, enzyme, bound_70851), spend(1, lasp_out)],
    )
    release = cycle(
        rate=off * bound_70851,
        per_cycle=[move(1, bound_70851, enzyme), form(1, lasp_out)],
    )
    convert = cycle(
        rate=turnover * bound_70851 * na_out / (half_na_out + na_out) * h_out / (half_h_out + h_out) * k_in / (half_k_in + k_in),
        per_cycle=[
            move(1, bound_70851, enzyme),
            spend(3, na_out),
            spend(1, h_out),
            spend(1, k_in),
            form(1, lasp_in),
            form(3, na_in),
            form(1, h_in),
            form(1, k_out),
        ],
        publish_extent=True,
    )


class Conversion71379(Component):
    source = (
        "RHEA:71379. O00341, PMID 9108121. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Borrow ion and cargo scales from the paired routes. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    dasp_out: Stock = reads_amount(U)
    na_out: Stock = reads_amount(U)
    h_out: Stock = reads_amount(U)
    k_in: Stock = reads_amount(U)
    dasp_in: Stock = reads_amount(U)
    na_in: Stock = reads_amount(U)
    h_in: Stock = reads_amount(U)
    k_out: Stock = reads_amount(U)
    bound_71379: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(0.16 / T, nonnegative=True)
    turnover = parameter(0.16 / T, nonnegative=True)
    half_na_out = parameter(3 * U, within=(0.001, 1000))
    half_h_out = parameter(1 * U, within=(0.001, 1000))
    half_k_in = parameter(2 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * dasp_out,
        per_cycle=[move(1, enzyme, bound_71379), spend(1, dasp_out)],
    )
    release = cycle(
        rate=off * bound_71379,
        per_cycle=[move(1, bound_71379, enzyme), form(1, dasp_out)],
    )
    convert = cycle(
        rate=turnover * bound_71379 * na_out / (half_na_out + na_out) * h_out / (half_h_out + h_out) * k_in / (half_k_in + k_in),
        per_cycle=[
            move(1, bound_71379, enzyme),
            spend(3, na_out),
            spend(1, h_out),
            spend(1, k_in),
            form(1, dasp_in),
            form(3, na_in),
            form(1, h_in),
            form(1, k_out),
        ],
        publish_extent=True,
    )


bound_70851 = cell.stock(cytosol, "eaat5_aspartate_bound_lasp_out_70851", U)
bound_71379 = cell.stock(cytosol, "eaat5_aspartate_bound_dasp_out_71379", U)
parts: tuple[Component, ...] = (
    Conversion70851(
        enzyme=enzyme, lasp_out=lasp_out, na_out=na_out,
        h_out=h_out, k_in=k_in, lasp_in=lasp_in, na_in=na_in, h_in=h_in, k_out=k_out, bound_70851=bound_70851,
    ).named("met_eaat5_aspartate_70851"),
    Access(pool=bound_70851, ceiling=4 / T).named("met_eaat5_aspartate_70851_bound_access"),
    Conversion71379(
        enzyme=enzyme, dasp_out=dasp_out, na_out=na_out,
        h_out=h_out, k_in=k_in, dasp_in=dasp_in, na_in=na_in, h_in=h_in, k_out=k_out, bound_71379=bound_71379,
    ).named("met_eaat5_aspartate_71379"),
    Access(pool=bound_71379, ceiling=4 / T).named("met_eaat5_aspartate_71379_bound_access"),
)
start: dict[Stock, Quantity] = {
    bound_70851: 0 * U,
    bound_71379: 0 * U,
}
