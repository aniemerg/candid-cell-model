"""MAR01454 RHEA:23285. Compete for cytosolic C5 units from PMVK/MVD.

At fixed IPP input compare TRIT1 loading and FPP available for dolichol
as FDPS varies. Three IPP equivalents yield FPP plus two PPi. Weight
geranyl by two and farnesyl by three in the C5 balance. No exchange
with the mitochondrial TRIT1 donor assumed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l02_dolichol import ipp, fpp, ppi
from runs.contributions.l06_trit1 import donor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CytosolicPrenylSupply(Component):
    source = (
        "Q13907 IUPHAR IDI1 target 646 recombinant human Km IPP 33 µM "
        "at pH 7 and 37 C, use PMVK local 100 µM/U. Assume equal "
        "affinity and turnover both ways for neutral reversible reference. "
        "P14324 human FDPS sequential allylic condensations, assume rapid "
        "GPP rebinding and dilute 1 T waits at unit inputs, buffered Mg. "
        "Use dolichol chain-extension PPi accounting."
    )
    isomerase: Stock = reads_amount(U)
    synthase: Stock = reads_amount(U)
    units: Stock = reads_amount(U)
    allyl: Stock = reads_amount(U)
    geranyl: Stock = reads_amount(U)
    farnesyl: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    _rate = turnover * isomerase / (0.33 * U + units + allyl)
    convert = flow(source=units, target=allyl, rate=_rate * units, publish_total=True)
    revert = flow(source=allyl, target=units, rate=_rate * allyl, publish_total=True)
    initiate = cycle(rate=activity * synthase * units * allyl,
                     per_cycle=[move(1, allyl, geranyl), spend(1, units), form(1, released)],
                     publish_extent=True)
    extend = cycle(rate=activity * synthase * units * geranyl,
                   per_cycle=[move(1, geranyl, farnesyl), spend(1, units), form(1, released)],
                   publish_extent=True)


idi1 = cell.stock(cytosol, "active_idi1", U)
fdps = cell.stock(cytosol, "active_fdps_sites", U)
gpp = cell.stock(cytosol, "geranyl_diphosphate", U)
parts: tuple[Component, ...] = (
    CytosolicPrenylSupply(isomerase=idi1, synthase=fdps, units=ipp, allyl=donor,
                          geranyl=gpp, farnesyl=fpp, released=ppi),
    Access(pool=donor).named("cytosolic_dmapp_access"),
    *(p for enzyme in (idi1, fdps) for p in (
        synthesis(enzyme, 0.05 * U / T, source="Balance unit mature supply as in PMVK."),
        degradation(enzyme, 0.05 / T, source="Borrow PMVK 20 T residence without mapping hepatocyte hours."),
    )),
)
start: dict[Stock, Quantity] = {idi1: 1 * U, fdps: 1 * U, gpp: 0 * U}
