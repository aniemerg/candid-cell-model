"""Hepatic cargo pulse through secretion of inactive factor IX zymogen.
Compare pro versus mature exit under shared FURIN demand from pro-GAS6.
Each held molecule counts in both the F9 and convertase balances.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_cdh1_cleavage import furin
from runs.contributions.l11_bglap import ProOsteocalcin
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ProFactorIX(ProOsteocalcin):
    source = (
        "R-HSA-159836. PMID 8473289 CHO secretion of human pro and "
        "mature factor IX with late FURIN processing. Select a "
        "carboxylated hepatic ER cohort and assume shared COPII export. "
        "Borrow pro-BGLAP 1/(U T) binding, 1 T committed cut with "
        "buffered water, 2/T cargo access and 2 T exit for either form. "
        "The proportions in normal hepatocytes are unknown."
    )


er, loaded, outbound, golgi, held, mature, peptide, intact, secreted = states = tuple(
    cell.stock(cytosol, "gla_f9_" + label, U) for label in (
        "er_pro", "copii", "outbound", "golgi_pro", "furin_bound", "zymogen", "propeptide",
        "outside_pro", "outside_zymogen",
    )
)
parts: tuple[Component, ...] = (
    Budding(cargo=er, capacity=free, loaded=loaded, outbound=outbound, arrived=golgi).named("pro_f9_exit"),
    ProFactorIX(pro=golgi, enzyme=furin, held=held, mature=mature, fragment=peptide,
                intact=intact, secreted=secreted),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
