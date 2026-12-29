"""MAR20049 P51648. Compare NAD available to SGPL1 product
oxidation during a finite terminal oxoacid pulse. One C22 skeleton
is retained and one NADH produced. Hold the diacid until very-long-
chain activation is resolved. No assumption of passive ester import.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l10_sgpl1 import (
    UnsaturatedAldehydeRecovery, dehydrogenase, saturated, odd, nad, nadh,
)
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TerminalOxidation(UnsaturatedAldehydeRecovery):
    source = (
        "PMID 18182499 supports microsomal NAD-dependent alcohol and "
        "ALDH3A2 oxidation in human very-long-chain diacid formation. "
        "Start after unresolved alcohol dehydrogenase. Assume trace "
        "C22 at the C16 aldehyde scale, 1/T maximum at unit NAD and "
        "1 U aldehyde midpoints. Buffer water and H+. Use inherited "
        "ALDH3A2 turnover without converting hepatocyte hours to T."
    )


oxo = cell.stock(cytosol, "22_oxodocosanoate", U)
acid = cell.stock(cytosol, "docosanedioate", U)
route = TerminalOxidation(sites=dehydrogenase, substrate=oxo, product=acid,
                           c16=saturated, c17=odd, ox=nad, red=nadh).named("docosanedioate_terminaloxidation")
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {oxo: 0 * U, acid: 0 * U}
