"""AS160 on IRAP-positive vesicles shares 14-3-3 and Rab10 with TBC1D1.

At equal AKT1 vary gamma and eta and compare Rab10-dependent GLUT4
tethering. Count one IRAP per vesicle-associated AS160, six phosphates
per marked form, and one dimer per occupied complex. Rab10 retains GDP.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l04_brf1_akt import active as akt
from runs.contributions.l05_mitf_ywha import AdapterBinding, gamma, eta
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_dennd4c import active, resting
from runs.contributions.l11_rab14 import active as rab14, inactive as gdp14
from runs.contributions.l08_rabin8 import active as rab8, resting as gdp8
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class AS160Switch(Component):
    source = (
        "Reactome R-HSA-1445133 and R-HSA-1445149 PMID 16762977 "
        "IRAP association, PMID 16880201 14-3-3 and GLUT4 transport. "
        "Assume one AS160 per stable IRAP site. Lump six transfers into "
        "one AKT1-dependent completion at one sixth the TBC1D1 rate. "
        "Assume rapid phosphatase action on exposed marked protein. "
        "Model 14-3-3 occupation as blocking local Rab10 access only. "
        "Borrow TBC1D1 unit GAP scale, 2 T release and 2/T access. "
        "No mapping of liver totals to active adipocyte fractions."
    )
    enzyme: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    rab: Stock = reads_amount(U)
    eight: Stock = reads_amount(U)
    fourteen: Stock = reads_amount(U)
    off8: Stock = reads_amount(U)
    off14: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    free_access = share(enzyme, capacity=limit * enzyme, grant=proportional)
    local_access = share(local, capacity=limit * local, grant=proportional)
    choice = share(marked, capacity=limit * marked, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    transfer = parameter((1 / 6) / (U * U * T), nonnegative=True)
    erase = parameter(0.5 / T, nonnegative=True)
    # R-HSA-1445143 PMID 15971998 isolated GAP domain assays support
    # Rab8A, Rab10 and Rab14. Assume equal 1 U apparent affinities for
    # accessible free pools. Preserve 1 per T at 1 U Rab10 alone.
    activity = parameter(2 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    _rate = activity * (local + marked) / (half + rab + eight + fourteen)
    bind = cycle(rate=binding * enzyme * site, per_cycle=[move(1, enzyme, local), spend(1, site)])
    leave = cycle(rate=release * local, per_cycle=[move(1, local, enzyme), form(1, site)])
    mark = cycle(rate=transfer * kinase * local * atp,
                 per_cycle=[move(1, local, marked), move(6, atp, adp)], publish_extent=True)
    restore = cycle(rate=erase * marked, per_cycle=[move(1, marked, local), form(6, pi)])
    reset8 = cycle(rate=_rate * eight, per_cycle=[move(1, eight, off8), form(1, pi)], publish_extent=True)
    reset14 = cycle(rate=_rate * fourteen, per_cycle=[move(1, fourteen, off14), form(1, pi)], publish_extent=True)
    reset = cycle(rate=_rate * rab,
                  per_cycle=[move(1, rab, inactive), form(1, pi)], publish_extent=True)


class AS160Capture(AdapterBinding):
    source = "Select one dimer per p-5S,T642-AS160:IRAP and borrow MITF binding and release rates."


free, irap, local, marked, bound_g, bound_h = (
    cell.stock(cytosol, name, U) for name in (
        "available_as160", "vesicle_irap", "irap_as160", "irap_as160_6p", "irap_as160_6p_ywhag", "irap_as160_6p_ywhah",
    )
)
parts: tuple[Component, ...] = (
    AS160Switch(enzyme=free, site=irap, local=local, kinase=akt, marked=marked, rab=active,
                eight=rab8, fourteen=rab14, off8=gdp8, off14=gdp14,
                inactive=resting, atp=atp_c, adp=adp_c, pi=phosphate_c),
    AS160Capture(factor=marked, vacant=gamma, bound=bound_g).named("as160_gamma"),
    AS160Capture(factor=marked, vacant=eta, bound=bound_h).named("as160_eta"),
    synthesis(free, 0 * U / T, source="Optional adipocyte AS160 pulse."),
    degradation(free, 0.1 / T, source="Borrow TBC1D1 free lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, irap, local, marked, bound_g, bound_h)}
