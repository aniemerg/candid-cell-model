"""Insulin-responsive GLUT4 recycling through GRP1 and ACAP1.

At matched endosomal GLUT4 and STX16 sites vary active AKT2. Compare
TRARG1 return and exocyst loading. Coated holds one GLUT4, ARF6-GTP,
clathrin capacity and ACAP1. Exchange releases GDP. Hydrolysis retains
GDP on ARF6. Count two phosphates per activated GRP1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_arap2 import mobile
from runs.contributions.l08_ap1b import lattice
from runs.contributions.l08_trarg1 import internal, mobile as vesicle
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_c2cd5 import akt2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class EndosomalExchange(Component):
    source = (
        "O43739 PMID 22609160 3T3-L1 adipocytes. Lump Akt-dependent "
        "S155/T280 activation and endosome recruitment into a single "
        "two-transfer completion by AKT2. Assume effective reset over "
        "2 T. Assign newly exchanged ARF6 to the local GLUT4 coat, "
        "borrowing CYTH1 unit-input exchange. Assume rapid capture of "
        "ACAP1 and exchangeable AP1B clathrin during budding and 1 T "
        "GAP-dependent uncoating before exocyst access. Retain shared "
        "STX16 allocation and basal TRARG1 pathway."
    )
    kinase: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    gef: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    arf: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    coated: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    marking = parameter(0.5 / (U * U * T), nonnegative=True)
    reset = parameter(0.5 / T, nonnegative=True)
    exchange = parameter(1 / (U * U * U * U * U * T), nonnegative=True)
    scission = parameter(1 / T, nonnegative=True)
    activate = cycle(rate=marking * kinase * free * atp,
                     per_cycle=[move(1, free, gef), move(2, atp, adp)])
    remove = cycle(rate=reset * gef, per_cycle=[move(1, gef, free), form(2, pi)])
    package = cycle(rate=exchange * gef * arf * donor * gap * coat * cargo,
                    per_cycle=[move(1, cargo, coated), spend(1, arf), move(1, donor, displaced),
                               spend(1, gap), spend(1, coat)])
    release = cycle(rate=scission * coated,
                    per_cycle=[move(1, coated, ready), form(1, arf), form(1, gap), form(1, coat), form(1, pi)],
                    publish_extent=True)


free, gef, gap, coated = states = tuple(cell.stock(cytosol, name, U) for name in (
    "available_cyth3", "endosomal_grp1_ps155_pt280", "available_acap1", "arf6_acap1_clathrin_glut4"))
parts: tuple[Component, ...] = (
    EndosomalExchange(kinase=akt2, free=free, gef=gef, atp=atp_c, adp=adp_c, pi=phosphate_c,
                      arf=mobile, donor=gtp, displaced=gdp, gap=gap, coat=lattice, cargo=internal,
                      coated=coated, ready=vesicle),
    *(rule for s in (free, gap) for rule in (
        Access(pool=s).named(s.key.replace(".", "_") + "_access"),
        synthesis(s, 0 * U / T, source="Optional adipocyte cohort."),
        degradation(s, 0.1 / T, source="Assume free mean lifetime 10 T, protected when recruited."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
