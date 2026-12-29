"""Follow a two-chain hepatic F10 cohort to zymogen secretion.
At fixed F9 input compare shared COPII and FURIN availability. Each
two-chain unit retains one disulfide-linked heavy and light chain.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_cdh1_cleavage import furin
from runs.contributions.l11_copii import Budding, SurfaceDelivery, free
from runs.contributions.l11_gas6 import GlaProcessing
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FactorXProcessing(GlaProcessing):
    source = (
        "R-HSA-159757 and R-HSA-159733. PMID 1599403 rat liver Golgi "
        "contains two-chain precursor retaining the light-chain propeptide. "
        "Assume rapid internal processing on Golgi arrival, intervening "
        "fragment untracked. Select the FURIN candidate for late propeptide "
        "removal only. PMID 8647460 COS-1 human F10 leaves protease identity "
        "uncertain and also finds a single-chain cohort omitted here. "
        "Borrow GAS6 bulk COPII, 1/(U T) capture, 1 T committed cleavage "
        "with buffered water and 2 T constitutive secretion."
    )


er, loaded, outbound, pro, held, mature, peptide, outside = states = tuple(
    cell.stock(cytosol, "gla_f10_" + label, U) for label in (
        "er_pro", "copii", "outbound", "two_chain_pro", "furin_bound", "zymogen",
        "light_chain_propeptide", "outside_zymogen",
    )
)
parts: tuple[Component, ...] = (
    Budding(cargo=er, capacity=free, loaded=loaded, outbound=outbound, arrived=pro).named("pro_f10_exit"),
    FactorXProcessing(pro=pro, enzyme=furin, held=held, mature=mature, peptide=peptide),
    SurfaceDelivery(arrived=mature, exposed=outside).named("f10_secretion"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
