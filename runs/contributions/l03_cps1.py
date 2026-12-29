"""Hepatic context selected by a CPS1 message and matrix ornithine pulse.

Human CPS1 P31327 RHEA:18029. PMID 23649895 recombinant enzyme
apparent Km 0.47 mM ATP, 1 mM ammonium. Borrow this ratio for the
same volume, leaving absolute scales illustrative. Treat both ATP
steps as one net cycle with a single effective ATP response. NAGS
product is an obligatory retained activator. NIT2 and GLUD1 supply
nitrogen. OTC (P00480, EC 2.1.3.3) transfers the carbamoyl group.
Count both released phosphates across the two reactions. Buffer H+.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l01_nags import nag
from runs.contributions.l01_nit2 import ammonium
from runs.contributions.l10_exchange import adp_m, atp_m
from runs.contributions.l10_propionyl import bicarbonate
from runs.contributions.l10_respiration import phosphate
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixCarbamoylation(Component):
    source = (
        "Assume 1 U half saturation for NAG, bicarbonate and ammonium. "
        "At saturation make one carbamoyl unit per enzyme per T. "
        "Choose equal capacity for OTC at unit stocks to expose a "
        "transient intermediate. Neglect reverse transfer."
    )
    synthetase: Stock = reads_amount(U)
    transferase: Stock = reads_amount(U)
    activator: Stock = reads_amount(U)
    nitrogen: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    carbamoyl: Stock = reads_amount(U)
    orn: Stock = reads_amount(U)
    cit: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    _available = synthetase * activator / (1 * U + activator)
    _occupied = _available * carbon / (1 * U + carbon) * nitrogen / (1 * U + nitrogen)
    generate = cycle(
        rate=turnover * _occupied * atp / (0.47 * U + atp),
        per_cycle=[spend(1, carbon), spend(1, nitrogen), spend(2, atp),
                   form(1, carbamoyl), form(2, adp), form(1, pi)], publish_extent=True,
    )
    use = cycle(
        rate=transfer * transferase * carbamoyl * orn,
        per_cycle=[spend(1, carbamoyl), spend(1, orn), form(1, cit), form(1, pi)],
        publish_extent=True,
    )


message = cell.stock(cytosol, "cps1_mrna", U)
engaged = cell.stock(cytosol, "cps1_ribosomes", U)
active, otc, carbamoyl, ornithine, citrulline = (
    cell.stock(matrix, name, U) for name in (
        "active_cps1", "active_otc_trimer", "carbamoyl_phosphate", "ornithine", "citrulline",
    )
)
# Treat import and maturation as rapid after translation.
delivery = tr.Translation(message=message, free=tr.free, engaged=engaged,
                          product=active).named("translate_cps1")
route = MatrixCarbamoylation(synthetase=active, transferase=otc, activator=nag,
                             nitrogen=ammonium, carbon=bicarbonate, atp=atp_m, adp=adp_m,
                             pi=phosphate, carbamoyl=carbamoyl, orn=ornithine, cit=citrulline)
parts: tuple[Component, ...] = (
    delivery, route,
    degradation(active, 0.05 / T, source="Borrow NAGS lifetime of 20 T."),
    synthesis(otc, 0.05 * U / T, source="Balance 1 U assembled matrix OTC."),
    degradation(otc, 0.05 / T, source="Borrow NAGS lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {
    message: 0 * U, engaged: 0 * U, active: 0 * U, otc: 1 * U,
    carbamoyl: 0 * U, ornithine: 0 * U, citrulline: 0 * U,
}
