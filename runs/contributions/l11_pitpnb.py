"""PI/PC exchange supports replenishment of Golgi PI4P for OSBP.

At fixed ER PI and ARF1 compare sterol transport and Golgi PC use by
SGMS1. Each round trades one PC for PI, then PI4KB spends one ATP.
Count one PI or PC per corresponding loaded shuttle in addition to
free lipid. Only unloaded ER-facing carrier is exposed to loss.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, flow, form, spend, proportional, reads_amount, share
from runs import expression_sources
from runs.contributions.l01_pitpna import er_pc, er_pi
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l11_arf1 import active
from runs.contributions.l11_osbp import pip
from runs.contributions.l11_sacm1l import product as golgi_pi
from runs.contributions.l12_osbp import pc
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class GolgiPiSupply(Component):
    source = (
        "P48739 RHEA:38571 PMC2848114 HeLa Golgi traffic requires both "
        "PI and PC transfer. PMC3442557 single class I lipid cavity. "
        "R-HSA-1483211. Assume equal areas, reversible diffusion of "
        "each loaded form and rapid replacement at the Golgi. Resolve "
        "ER unloading and loading separately. Set each of five steps "
        "to 5/T at unit lipid to preserve the old 1 T one-way scale "
        "in the absence of reverse flux. PMID 10559940 "
        "ARF-dependent Golgi PI4Kbeta recruitment. Assume unit ARF1 half "
        "response and buffered Mg. Borrow PITPNA 1/T turnover at unit "
        "inputs and 2/T lipid access. No enforced coupling to COPI."
    )
    shuttle: Stock = reads_amount(U)
    pi_depart: Stock = reads_amount(U)
    pi_arrive: Stock = reads_amount(U)
    pc_depart: Stock = reads_amount(U)
    pc_arrive: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    arf: Stock = reads_amount(U)
    pi_er: Stock = reads_amount(U)
    pc_er: Stock = reads_amount(U)
    pi_g: Stock = reads_amount(U)
    pc_g: Stock = reads_amount(U)
    pip_g: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    exchange = parameter(5 / (U * T), nonnegative=True)
    transit = parameter(5 / T, nonnegative=True)
    catalysis = parameter(1 / (U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pi_g, capacity=ceiling * pi_g, grant=proportional)
    load_pi = cycle(rate=exchange * shuttle * pi_er,
                    per_cycle=[move(1, shuttle, pi_depart), spend(1, pi_er)])
    unload_pi = cycle(rate=transit * pi_depart,
                      per_cycle=[move(1, pi_depart, shuttle), form(1, pi_er)])
    forward = flow(source=pi_depart, target=pi_arrive, rate=transit * pi_depart)
    back = flow(source=pi_arrive, target=pi_depart, rate=transit * pi_arrive)
    deliver = cycle(rate=exchange * pi_arrive * pc_g,
                    per_cycle=[move(1, pi_arrive, pc_depart), move(1, pc_g, pi_g)], publish_extent=True)
    return_pi = cycle(rate=exchange * pc_depart * pi_g,
                      per_cycle=[move(1, pc_depart, pi_arrive), move(1, pi_g, pc_g)], publish_extent=True)
    inward = flow(source=pc_depart, target=pc_arrive, rate=transit * pc_depart, publish_total=True)
    outward = flow(source=pc_arrive, target=pc_depart, rate=transit * pc_arrive)
    unload_pc = cycle(rate=transit * pc_arrive,
                      per_cycle=[move(1, pc_arrive, shuttle), form(1, pc_er)])
    load_pc = cycle(rate=exchange * shuttle * pc_er,
                    per_cycle=[move(1, shuttle, pc_arrive), spend(1, pc_er)])
    mark = cycle(rate=catalysis * kinase * pi_g * atp * arf / (1 * U + arf),
                 per_cycle=[move(1, pi_g, pip_g), move(1, atp, adp)], publish_extent=True)


shuttle = cell.stock(cytosol, "active_pitpnb", U)
kinase = cell.stock(cytosol, "recruitable_pi4kb", U)
pi_depart, pi_arrive, pc_depart, pc_arrive = loaded = tuple(
    cell.stock(cytosol, "pitpnb_" + label, U) for label in ("er_pi", "golgi_pi", "golgi_pc", "er_pc")
)
parts: tuple[Component, ...] = (
    Access(pool=shuttle).named("pitpnb_free_access"),
    GolgiPiSupply(pi_depart=pi_depart, pi_arrive=pi_arrive, pc_depart=pc_depart, pc_arrive=pc_arrive,
                  shuttle=shuttle, kinase=kinase, arf=active, pi_er=er_pi, pc_er=er_pc,
                  pi_g=golgi_pi, pc_g=pc, pip_g=pip, atp=atp_c, adp=adp_c),
    *(part for protein in (shuttle, kinase) for part in (
        synthesis(protein, 0 * U / T, source="Optional Golgi replenishment pulse."),
        degradation(protein, 0.1 / T, source="Assume 10 T lifetime as for SAC1."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (shuttle, kinase, *loaded)}


# PI4KB (UniProt Q9UBF8, RHEA:19877) supplies the cytosol pool read by GolgiPiSupply.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "PI4KB", kinase, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
