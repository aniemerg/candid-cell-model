"""URAT1 exchanges apical urate or orotate for intracellular nicotinate.

Use a common apical fluid with OAT10 in this renal comparison.
Incoming urate and orotate compete at free URAT1 sites with the
lactate-supported routes. Charge-balanced exchange withdraws one
nicotinate from NAPRT and returns it to the OAT10 bath. Orotate
joins the CAD pathway. This is an initial uptake approximation.
The urate and orotate uptake measurements used for lactate in
l11_urat1 do not identify nicotinate-dependent rate constants.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_cad import orotate as oro_in
from runs.contributions.l08_oat10 import bath as nic_out
from runs.contributions.l10_naprt import nicotinate as nic_in
from runs.contributions.l11_urat1 import carrier as enzyme
from runs.contributions.l11_urat1 import orotate_o as oro_out
from runs.contributions.l11_urat1 import urate as urate_in
from runs.contributions.l11_urat1 import urate_o as urate_out
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion72023(Component):
    source = (
        "RHEA:72023. Q96S37, PMIDs 12024214 and 21350910. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    urate_out: Stock = reads_amount(U)
    nic_in: Stock = reads_amount(U)
    urate_in: Stock = reads_amount(U)
    nic_out: Stock = reads_amount(U)
    bound_72023: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * urate_out,
        per_cycle=[move(1, enzyme, bound_72023), spend(1, urate_out)],
    )
    release = cycle(
        rate=off * bound_72023,
        per_cycle=[move(1, bound_72023, enzyme), form(1, urate_out)],
    )
    convert = cycle(
        rate=turnover * bound_72023 * nic_in / (half + nic_in),
        per_cycle=[
            move(1, bound_72023, enzyme),
            spend(1, nic_in),
            form(1, urate_in),
            form(1, nic_out),
        ],
        publish_extent=True,
    )


class Conversion72039(Component):
    source = (
        "RHEA:72039. Q96S37, PMIDs 12024214 and 21350910. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    oro_out: Stock = reads_amount(U)
    nic_in: Stock = reads_amount(U)
    oro_in: Stock = reads_amount(U)
    nic_out: Stock = reads_amount(U)
    bound_72039: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * oro_out,
        per_cycle=[move(1, enzyme, bound_72039), spend(1, oro_out)],
    )
    release = cycle(
        rate=off * bound_72039,
        per_cycle=[move(1, bound_72039, enzyme), form(1, oro_out)],
    )
    convert = cycle(
        rate=turnover * bound_72039 * nic_in / (half + nic_in),
        per_cycle=[
            move(1, bound_72039, enzyme),
            spend(1, nic_in),
            form(1, oro_in),
            form(1, nic_out),
        ],
        publish_extent=True,
    )


bound_72023 = cell.stock(cytosol, "urat1_nicotinate_bound_urate_out_72023", U)
bound_72039 = cell.stock(cytosol, "urat1_nicotinate_bound_oro_out_72039", U)
parts: tuple[Component, ...] = (
    Conversion72023(
        enzyme=enzyme, urate_out=urate_out, nic_in=nic_in,
        urate_in=urate_in, nic_out=nic_out, bound_72023=bound_72023,
    ).named("met_urat1_nicotinate_72023"),
    Access(pool=bound_72023, ceiling=4 / T).named("met_urat1_nicotinate_72023_bound_access"),
    Conversion72039(
        enzyme=enzyme, oro_out=oro_out, nic_in=nic_in,
        oro_in=oro_in, nic_out=nic_out, bound_72039=bound_72039,
    ).named("met_urat1_nicotinate_72039"),
    Access(pool=bound_72039, ceiling=4 / T).named("met_urat1_nicotinate_72039_bound_access"),
)
start: dict[Stock, Quantity] = {
    bound_72023: 0 * U,
    bound_72039: 0 * U,
}
