"""A conditional Golgi SLC35B4 cohort exchanges either of two UDP sugars for UMP.

PMID 29867058 supports variable secretory localization. Count only
the Golgi fraction. UDP-GlcNAc uses the existing SLC35A5 pools and
UMP follows the SLC35A2 convention. Borrow one UMP per donor and
symmetric kinetic scales. Donor binds first on either side. Exchange
requires free UMP on the trans side and gives one uridyl group in
each direction. Do not count UDP as UMP. UXS1 already supplies the
luminal UDP-xylose used by linker synthesis. Cytosolic UDP-xylose
starts unspecified. Reverse movement can populate it. This does not
imply a new pathway of cytosolic synthesis or ER exchange.

The enzyme stock counts active sites. Effective supply includes
synthesis, assembly, maturation and delivery to the indicated face.
The population is optional. Zero initial abundance leaves activity
conditional on an explicit enzyme cohort. Only free sites undergo
first-order loss with an assumed 50 T mean residence. The 4/T access
limit allows binding alongside turnover at ordinary reference amounts.
Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_dolichol import ump
from runs.contributions.l02_glycan import donor as glcnac
from runs.contributions.l03_dystroglycan import xylose as xyl_lumen
from runs.contributions.l03_gale import counter
from runs.contributions.l11_slc35a5 import lumen
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion5462(Component):
    source = (
        "GO:0005462. Q969S0, PMID 15911612 (IDA). "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    glcnac: Stock = reads_amount(U)
    counter: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    ump: Stock = reads_amount(U)
    bound_5462: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * glcnac,
        per_cycle=[move(1, enzyme, bound_5462), spend(1, glcnac)],
    )
    release = cycle(
        rate=off * bound_5462,
        per_cycle=[move(1, bound_5462, enzyme), form(1, glcnac)],
    )
    convert = cycle(
        rate=turnover * bound_5462 * counter / (half + counter),
        per_cycle=[
            move(1, bound_5462, enzyme),
            spend(1, counter),
            form(1, lumen),
            form(1, ump),
        ],
        publish_extent=True,
    )


class Conversion5464(Component):
    source = (
        "GO:0005464. Q969S0, PMID 15911612 (IDA). "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    xyl: Stock = reads_amount(U)
    counter: Stock = reads_amount(U)
    xyl_lumen: Stock = reads_amount(U)
    ump: Stock = reads_amount(U)
    bound_5464: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * xyl,
        per_cycle=[move(1, enzyme, bound_5464), spend(1, xyl)],
    )
    release = cycle(
        rate=off * bound_5464,
        per_cycle=[move(1, bound_5464, enzyme), form(1, xyl)],
    )
    convert = cycle(
        rate=turnover * bound_5464 * counter / (half + counter),
        per_cycle=[
            move(1, bound_5464, enzyme),
            spend(1, counter),
            form(1, xyl_lumen),
            form(1, ump),
        ],
        publish_extent=True,
    )


class Conversion5462Reverse(Component):
    source = (
        "GO:0005462. Q969S0, PMID 15911612 (IDA). "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    ump: Stock = reads_amount(U)
    glcnac: Stock = reads_amount(U)
    counter: Stock = reads_amount(U)
    bound_5462_back: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * lumen,
        per_cycle=[move(1, enzyme, bound_5462_back), spend(1, lumen)],
    )
    release = cycle(
        rate=off * bound_5462_back,
        per_cycle=[move(1, bound_5462_back, enzyme), form(1, lumen)],
    )
    convert = cycle(
        rate=turnover * bound_5462_back * ump / (half + ump),
        per_cycle=[
            move(1, bound_5462_back, enzyme),
            spend(1, ump),
            form(1, glcnac),
            form(1, counter),
        ],
        publish_extent=True,
    )


class Conversion5464Reverse(Component):
    source = (
        "GO:0005464. Q969S0, PMID 15911612 (IDA). "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    xyl_lumen: Stock = reads_amount(U)
    ump: Stock = reads_amount(U)
    xyl: Stock = reads_amount(U)
    counter: Stock = reads_amount(U)
    bound_5464_back: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * xyl_lumen,
        per_cycle=[move(1, enzyme, bound_5464_back), spend(1, xyl_lumen)],
    )
    release = cycle(
        rate=off * bound_5464_back,
        per_cycle=[move(1, bound_5464_back, enzyme), form(1, xyl_lumen)],
    )
    convert = cycle(
        rate=turnover * bound_5464_back * ump / (half + ump),
        per_cycle=[
            move(1, bound_5464_back, enzyme),
            spend(1, ump),
            form(1, xyl),
            form(1, counter),
        ],
        publish_extent=True,
    )


xyl = cell.stock(cytosol, "udp_xylose", U)
enzyme = cell.stock(cytosol, "golgi_slc35b4", U)
bound_5462 = cell.stock(cytosol, "slc35b4_donors_bound_glcnac_5462", U)
bound_5464 = cell.stock(cytosol, "slc35b4_donors_bound_xyl_5464", U)
bound_5462_back = cell.stock(cytosol, "slc35b4_donors_bound_lumen_5462_back", U)
bound_5464_back = cell.stock(cytosol, "slc35b4_donors_bound_xyl_lumen_5464_back", U)
parts: tuple[Component, ...] = (
    synthesis(enzyme, 0 * U / T, source="Conditional input only. No replenishment during the pulse."),
    degradation(enzyme, 0.02 / T, source="Assume a 50 T mean lifetime for free active sites."),
    Access(pool=enzyme, ceiling=4 / T).named("met_slc35b4_donors_enzyme_access"),
    Conversion5462(
        enzyme=enzyme, glcnac=glcnac, counter=counter,
        lumen=lumen, ump=ump, bound_5462=bound_5462,
    ).named("met_slc35b4_donors_5462"),
    Access(pool=bound_5462, ceiling=4 / T).named("met_slc35b4_donors_5462_bound_access"),
    Conversion5464(
        enzyme=enzyme, xyl=xyl, counter=counter,
        xyl_lumen=xyl_lumen, ump=ump, bound_5464=bound_5464,
    ).named("met_slc35b4_donors_5464"),
    Access(pool=bound_5464, ceiling=4 / T).named("met_slc35b4_donors_5464_bound_access"),
    Conversion5462Reverse(
        enzyme=enzyme, lumen=lumen, ump=ump,
        glcnac=glcnac, counter=counter, bound_5462_back=bound_5462_back,
    ).named("met_slc35b4_donors_5462_back"),
    Access(pool=bound_5462_back, ceiling=4 / T).named("met_slc35b4_donors_5462_back_bound_access"),
    Conversion5464Reverse(
        enzyme=enzyme, xyl_lumen=xyl_lumen, ump=ump,
        xyl=xyl, counter=counter, bound_5464_back=bound_5464_back,
    ).named("met_slc35b4_donors_5464_back"),
    Access(pool=bound_5464_back, ceiling=4 / T).named("met_slc35b4_donors_5464_back_bound_access"),
)
start: dict[Stock, Quantity] = {
    xyl: 0 * U,
    enzyme: 0 * U,
    bound_5462: 0 * U,
    bound_5464: 0 * U,
    bound_5462_back: 0 * U,
    bound_5464_back: 0 * U,
}
