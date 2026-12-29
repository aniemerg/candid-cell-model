"""At fixed stimulated GLUT4 pulse vary DENND4C and compare glucose
entry and exocyst availability for connexons. Count loaded once in
GTP-Rab10 and once in GLUT4. Count free plus bound guanine
nucleotides. Each reset yields one phosphate and GDP stays bound.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_trarg1 import mobile, held
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_exocyst import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RabTenDelivery(Component):
    source = (
        "R-HSA-8876188 PMID 20937701 and PMID 21454697 adipocyte "
        "GLUT4 translocation. Select DENND4C and a membrane-accessible "
        "GDP-Rab10 pulse after prenylation and GDI release. Assume one "
        "Rab per vesicle equivalent and exocyst handoff through permissive "
        "effectors. Borrow BLOC3 unit exchange and free 0.25/T reset. "
        "Match MYO1C 1 T unit capture and 2/T access. Assume immediate "
        "GTP hydrolysis after successful handoff. Buffer water and H+."
    )
    gef: Stock = reads_amount(U)
    gdp_rab: Stock = reads_amount(U)
    gtp_rab: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    tethered: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(gtp_rab, capacity=limit * gtp_rab, grant=proportional)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    reset = parameter(0.25 / T, nonnegative=True)
    handoff = parameter(1 / (U * T), nonnegative=True)
    activate = cycle(rate=exchange * gef * gdp_rab * gtp,
                     per_cycle=[move(1, gdp_rab, gtp_rab), move(1, gtp, gdp)], publish_extent=True)
    hydrolyze = cycle(rate=reset * gtp_rab, per_cycle=[move(1, gtp_rab, gdp_rab), form(1, pi)])
    load = cycle(rate=capture * gtp_rab * cargo,
                 per_cycle=[move(1, cargo, loaded), spend(1, gtp_rab)])
    deliver = cycle(rate=handoff * loaded * site,
                    per_cycle=[move(1, loaded, tethered), spend(1, site), form(1, gdp_rab), form(1, pi)],
                    publish_extent=True)


gef, resting, active, loaded = (
    cell.stock(cytosol, name, U) for name in
    ("active_dennd4c", "rab10_gdp", "rab10_gtp", "glut4_rab10_gtp")
)
parts: tuple[Component, ...] = (
    RabTenDelivery(gef=gef, gdp_rab=resting, gtp_rab=active, gtp=gtp, gdp=gdp, pi=phosphate_c,
                   cargo=mobile, loaded=loaded, site=free, tethered=held),
    synthesis(gef, 0 * U / T, source="Optional adipocyte GEF cohort."),
    degradation(gef, 0.1 / T, source="Borrow RIC1 10 T GEF lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (gef, resting, active, loaded)}
