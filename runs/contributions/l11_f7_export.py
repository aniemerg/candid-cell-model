"""Extend the hepatic BMAL1 to POFUT1 route to secreted F7 cargo.
With a finite reduced K pulse compare COPII loading and Golgi FURIN
occupancy. Count ten carbon additions and epoxides per completed chain.
No activity assigned to the extracellular products.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l03_bbox1 import gas
from runs.contributions.l06_cdh1_cleavage import furin
from runs.contributions.l07_f7 import modified
from runs.contributions.l10_maoa import oxygen
from runs.contributions.l11_bglap import ProOsteocalcin
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class HepaticCarboxylation(Component):
    source = (
        "R-HSA-159783. PMID 1633870 ten FVII Gla sites. GGCX chemistry "
        "JTH PII S1538783622050425. Assume fully coupled processive "
        "completion with buffered water, fast ER gas equilibration and "
        "no vitamin K recycling during this pulse. Order after POFUT1 "
        "for bookkeeping, remaining glycosylation implicit. Assume one "
        "site/T per saturated enzyme like POFUT1, 1 U midpoint for "
        "chain and each small molecule. Lump partial chains."
    )
    enzyme: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    epoxide: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    oxidant: Stock = reads_amount(U)
    turnover = parameter(0.1 / T, nonnegative=True)
    finish = cycle(
        rate=turnover * enzyme * cargo / (1 * U + cargo) * reduced / (1 * U + reduced)
             * oxidant / (1 * U + oxidant) * carbon / (1 * U + carbon),
        per_cycle=[move(1, cargo, product), move(10, reduced, epoxide), spend(10, carbon), spend(10, oxidant)],
        publish_extent=True,
    )


class ProFactorVII(ProOsteocalcin):
    source = (
        "PMID 18000603 CHO-K1 FVII secretion can precede propeptide "
        "removal. Follow the fully modified cohort only. Assume COPII "
        "export and FURIN as for F9 with 1/(U T) capture, 1 T cleavage "
        "and 2 T exit. No inference of absolute dependence on Gla."
    )


ggcx, reduced, epoxide = (
    cell.stock(cytosol, name, U) for name in ("er_active_ggcx", "er_vitamin_k_hydroquinone", "er_vitamin_k_epoxide")
)
er, loaded, outbound, golgi, held, mature, peptide, intact, secreted = states = tuple(
    cell.stock(cytosol, "gla_f7_" + label, U) for label in (
        "er_pro", "copii", "outbound", "golgi_pro", "furin_bound", "zymogen", "propeptide",
        "outside_pro", "outside_zymogen",
    )
)
parts: tuple[Component, ...] = (
    HepaticCarboxylation(enzyme=ggcx, cargo=modified, product=er, reduced=reduced, epoxide=epoxide,
                         carbon=gas, oxidant=oxygen),
    synthesis(ggcx, 0.1 * U / T, source="Assume replacement at 1 U of ER GGCX."),
    degradation(ggcx, 0.1 / T, source="Assume 10 T active lifetime."),
    Budding(cargo=er, capacity=free, loaded=loaded, outbound=outbound, arrived=golgi).named("pro_f7_exit"),
    ProFactorVII(pro=golgi, enzyme=furin, held=held, mature=mature, fragment=peptide,
                 intact=intact, secreted=secreted),
)
start: dict[Stock, Quantity] = {ggcx: 1 * U, reduced: 0 * U, epoxide: 0 * U, **{s: 0 * U for s in states}}
