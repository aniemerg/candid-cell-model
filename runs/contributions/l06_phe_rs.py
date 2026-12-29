"""Compare PAH tyrosine output as LCMT2 supplies terminal Phe acceptors.
Count both free, charged and factor-bound RNA forms. Each transfer stores
one phenylalanine and returns AMP and PPi. Track optional eEF1A1 occupancy.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l05_spr import phe
from runs.contributions.l06_lcmt2 import modified, wybutosine
from runs.contributions.l06_pat1 import ProlineCharging
from runs.contributions.l06_iars1 import TernaryRecruitment
from runs.contributions.l02_eef1a1 import loaded
from runs.contributions.l10_exchange import atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PheCharging(ProlineCharging):
    source = (
        "R-HSA-379848. Human cytosolic PheRS structure S0969212610000353 "
        "supports (FARSA:FARSB)2. Count intact enzyme in U. Borrow EPRS1 "
        "effective 1/(U^3 T) per complex including site multiplicity. Assume "
        "equal low-load rates for yW and OHyW. Exclude unfinished substrates."
    )


class PheAccess(Component):
    source = "Assume 2/T Phe access shared with PAH."
    substrate: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(substrate, capacity=ceiling * substrate, grant=proportional)


active = cell.stock(cytosol, "active_farsa_farsb_tetramer", U)
forms = {"yw": wybutosine, "ohyw": modified}
charged = {k: cell.stock(cytosol, "phe_trna_" + k, U) for k in forms}
bound = {k: cell.stock(cytosol, "eef1a1_gtp_phe_trna_" + k, U) for k in forms}
parts: tuple[Component, ...] = (
    PheAccess(substrate=phe),
    *(part for k, free in forms.items() for part in (
        PheCharging(ligase=active, free=phe, empty=free, charged=charged[k],
                    atp=atp_c, released=amp, phosphate=ppi).named("charge_phe_" + k),
        TernaryRecruitment(charged=charged[k], factor=loaded, bound=bound[k]).named("present_phe_" + k),
    )),
    synthesis(active, 0.025 * U / T, source="Assume assembly balancing 0.5 U complex."),
    degradation(active, 0.05 / T, source="Borrow EPRS1 20 T lifetime."),
)
start: dict[Stock, Quantity] = {
    active: 0.5 * U, **{s: 0 * U for s in (*charged.values(), *bound.values())},
}
