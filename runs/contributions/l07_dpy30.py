"""Q9C005. BIG1 at the trans-Golgi draws on exchangeable DPY30.

PMID 19651892 and PMC2909266 support BIG1-dependent TGN localization
in mammalian cells. Assume one dimer per docked BIG1, borrowing the
stoichiometry of ASH2L docking. Allow only soluble dimers to exchange
across the nuclear boundary. No displacement of ASH2L from WRAD.

Compare early nuclear ASH2L loading and downstream RAD formation with
and without ARL1-dependent BIG1 recruitment at equal soluble DPY30.
Each TGN contact holds one ARL1-GTP, one BIG1 and two DPY30 chains.
Retain exchange activity on both docked forms. Assume DPY30 leaves
before BIG1 undocking. No new motor or ciliary pool is supplied.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions import l11_big1 as big
from runs.contributions.l07_ash2l import dimer
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DpyTransit(Component):
    source = "Assume symmetric 1 T free dimer transit in amount units. Compartment volumes unresolved."
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    enter = flow(source=outside, target=inside, rate=transit * outside)
    exit_nucleus = flow(source=inside, target=outside, rate=transit * inside)


class DpyDocking(BAF45Binding):
    source = "Borrow BIG1 1/(U T) docking and 2 T residence for reversible recruitment."


class OccupiedExchange(Component):
    source = "Match l11_big1 exactly in absence of evidence for a change in ARF1 exchange kinetics."
    enzyme: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    turnover = parameter(4 / T, nonnegative=True)
    exchange = cycle(rate=turnover * enzyme * resting / (1 * U + resting) * donor / (1 * U + donor),
                     per_cycle=[move(1, resting, loaded), move(1, donor, released)], publish_extent=True)


mobile = cell.stock(cytosol, "mobile_dpy30_dimer", U)
held = cell.stock(cytosol, "tgn_arl1_gtp_big1_dpy30_dimer", U)
parts: tuple[Component, ...] = (
    DpyTransit(inside=dimer, outside=mobile),
    DpyDocking(scaffold=big.docked, partner=mobile, assembled=held),
    OccupiedExchange(enzyme=held, resting=big.inactive, loaded=big.active,
                     donor=big.gtp, released=big.gdp),
    *(RemodelerAccess(pool=s).named(f"dpy30_access_{i}") for i, s in enumerate((dimer, mobile, big.docked))),
)
start: dict[Stock, Quantity] = {mobile: 0 * U, held: 0 * U}
