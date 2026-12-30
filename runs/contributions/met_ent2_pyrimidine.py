"""ENT2 equilibrates thymidine and cytidine across the plasma membrane.

Extracellular NT5E releases both substrates from the corresponding
monophosphates. Reserve the same surface sites used by inosine and
purine bases. The ribose nucleoside feeds UCK1 or CDA. Its deoxyribose
counterpart feeds TK1 or thymidine phosphorylase. Assign each cargo
symmetric transport under equal accessible volumes, with no sodium
cost. Retain 0.05/T turnover from the illustrative ENT2 comparison
without transferring its measured inosine Km.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 0.05/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_ent2 import carrier as enzyme
from runs.contributions.l10_nt5e import cytidine as cyt_out
from runs.contributions.l10_nt5e import dt as dt_out
from runs.contributions.l11_cnt3 import inside as dt_in
from runs.contributions.l11_nt5c3a import cytidine as cyt_in
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion75363(Component):
    source = (
        "RHEA:75363. Q14542, PMIDs 12527552, 10722669 and 12590919. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    dt_out: Stock = reads_amount(U)
    dt_in: Stock = reads_amount(U)
    bound_75363: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(0.05 / T, nonnegative=True)
    turnover = parameter(0.05 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * dt_out,
        per_cycle=[move(1, enzyme, bound_75363), spend(1, dt_out)],
    )
    release = cycle(
        rate=off * bound_75363,
        per_cycle=[move(1, bound_75363, enzyme), form(1, dt_out)],
    )
    convert = cycle(
        rate=turnover * bound_75363,
        per_cycle=[
            move(1, bound_75363, enzyme),
            form(1, dt_in),
        ],
        publish_extent=True,
    )


class Conversion75367(Component):
    source = (
        "RHEA:75367. Q14542, PMIDs 12527552, 10722669 and 12590919. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    cyt_out: Stock = reads_amount(U)
    cyt_in: Stock = reads_amount(U)
    bound_75367: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.05 / T, nonnegative=True)
    turnover = parameter(0.05 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * cyt_out,
        per_cycle=[move(1, enzyme, bound_75367), spend(1, cyt_out)],
    )
    release = cycle(
        rate=off * bound_75367,
        per_cycle=[move(1, bound_75367, enzyme), form(1, cyt_out)],
    )
    convert = cycle(
        rate=turnover * bound_75367,
        per_cycle=[
            move(1, bound_75367, enzyme),
            form(1, cyt_in),
        ],
        publish_extent=True,
    )


class Conversion75363Reverse(Component):
    source = (
        "RHEA:75363. Q14542, PMIDs 12527552, 10722669 and 12590919. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    dt_in: Stock = reads_amount(U)
    dt_out: Stock = reads_amount(U)
    bound_75363_back: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(0.05 / T, nonnegative=True)
    turnover = parameter(0.05 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * dt_in,
        per_cycle=[move(1, enzyme, bound_75363_back), spend(1, dt_in)],
    )
    release = cycle(
        rate=off * bound_75363_back,
        per_cycle=[move(1, bound_75363_back, enzyme), form(1, dt_in)],
    )
    convert = cycle(
        rate=turnover * bound_75363_back,
        per_cycle=[
            move(1, bound_75363_back, enzyme),
            form(1, dt_out),
        ],
        publish_extent=True,
    )


class Conversion75367Reverse(Component):
    source = (
        "RHEA:75367. Q14542, PMIDs 12527552, 10722669 and 12590919. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    cyt_in: Stock = reads_amount(U)
    cyt_out: Stock = reads_amount(U)
    bound_75367_back: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.05 / T, nonnegative=True)
    turnover = parameter(0.05 / T, nonnegative=True)
    bind = cycle(
        rate=capture * enzyme * cyt_in,
        per_cycle=[move(1, enzyme, bound_75367_back), spend(1, cyt_in)],
    )
    release = cycle(
        rate=off * bound_75367_back,
        per_cycle=[move(1, bound_75367_back, enzyme), form(1, cyt_in)],
    )
    convert = cycle(
        rate=turnover * bound_75367_back,
        per_cycle=[
            move(1, bound_75367_back, enzyme),
            form(1, cyt_out),
        ],
        publish_extent=True,
    )


bound_75363 = cell.stock(cytosol, "ent2_pyrimidine_bound_dt_out_75363", U)
bound_75367 = cell.stock(cytosol, "ent2_pyrimidine_bound_cyt_out_75367", U)
bound_75363_back = cell.stock(cytosol, "ent2_pyrimidine_bound_dt_in_75363_back", U)
bound_75367_back = cell.stock(cytosol, "ent2_pyrimidine_bound_cyt_in_75367_back", U)
parts: tuple[Component, ...] = (
    Conversion75363(
        enzyme=enzyme, dt_out=dt_out, dt_in=dt_in,
        bound_75363=bound_75363,
    ).named("met_ent2_pyrimidine_75363"),
    Access(pool=bound_75363, ceiling=4 / T).named("met_ent2_pyrimidine_75363_bound_access"),
    Conversion75367(
        enzyme=enzyme, cyt_out=cyt_out, cyt_in=cyt_in,
        bound_75367=bound_75367,
    ).named("met_ent2_pyrimidine_75367"),
    Access(pool=bound_75367, ceiling=4 / T).named("met_ent2_pyrimidine_75367_bound_access"),
    Conversion75363Reverse(
        enzyme=enzyme, dt_in=dt_in, dt_out=dt_out,
        bound_75363_back=bound_75363_back,
    ).named("met_ent2_pyrimidine_75363_back"),
    Access(pool=bound_75363_back, ceiling=4 / T).named("met_ent2_pyrimidine_75363_back_bound_access"),
    Conversion75367Reverse(
        enzyme=enzyme, cyt_in=cyt_in, cyt_out=cyt_out,
        bound_75367_back=bound_75367_back,
    ).named("met_ent2_pyrimidine_75367_back"),
    Access(pool=bound_75367_back, ceiling=4 / T).named("met_ent2_pyrimidine_75367_back_bound_access"),
)
start: dict[Stock, Quantity] = {
    bound_75363: 0 * U,
    bound_75367: 0 * U,
    bound_75363_back: 0 * U,
    bound_75367_back: 0 * U,
}
