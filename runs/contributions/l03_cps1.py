"""Hepatic context selected by a CPS1 message and matrix ornithine pulse.

Human CPS1 P31327 RHEA:18029. PMID 23649895 recombinant enzyme
apparent Km 0.47 mM ATP, 1 mM ammonium. Borrow this ratio for the
same volume, leaving absolute scales illustrative. MAR08654 and PMID 26592762
support two phosphorylation sites connected by a carbamate tunnel.
Pool short-lived carboxyphosphate with ammonia capture. Use the
same apparent ATP scale at both sites as a sensitivity assumption. NAGS
product is an obligatory retained activator. NIT2 and GLUD1 supply
nitrogen. OTC (P00480, EC 2.1.3.3) transfers the carbamoyl group.
Count both released phosphates across the two reactions. Buffer H+.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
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
        "transient intermediate. Reverse OTC in l03_otc_reverse."
    )
    synthetase: Stock = reads_amount(U)
    tunnel: Stock = reads_amount(U)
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
    # Two mean half-T waits at saturation preserve the net cycle time.
    turnover = parameter(2 / T, nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    _available = synthetase * activator / (1 * U + activator)
    _occupied = _available * carbon / (1 * U + carbon) * nitrogen / (1 * U + nitrogen)
    capture = cycle(
        rate=turnover * _occupied * atp / (0.47 * U + atp),
        per_cycle=[spend(1, carbon), spend(1, nitrogen), spend(1, atp), spend(1, synthetase),
                   form(1, tunnel), form(1, adp), form(1, pi)], publish_extent=True,
    )
    # Assume activation persists during transfer to the second site.
    generate = cycle(
        rate=turnover * tunnel * atp / (0.47 * U + atp),
        per_cycle=[spend(1, tunnel), spend(1, atp), form(1, synthetase),
                   form(1, carbamoyl), form(1, adp)], publish_extent=True,
    )
    use = cycle(
        rate=transfer * transferase * carbamoyl * orn,
        per_cycle=[spend(1, carbamoyl), spend(1, orn), form(1, cit), form(1, pi)],
        publish_extent=True,
    )


bound = cell.stock(matrix, "cps1_carbamate", U)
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
route = MatrixCarbamoylation(synthetase=active, tunnel=bound, transferase=otc, activator=nag,
                             nitrogen=ammonium, carbon=bicarbonate, atp=atp_m, adp=adp_m,
                             pi=phosphate, carbamoyl=carbamoyl, orn=ornithine, cit=citrulline)
parts: tuple[Component, ...] = (
    delivery, route,
    Access(pool=active).named("free_cps1_access"),
    # Mathieson PMID 29449567 row 6860, human hepatocyte half-lives
    # 135.019 and 150.514 h. Use mean for free CPS1 at 10 min/T.
    degradation(active, 0.693147 / (142.7665 * 6 * T), source="Protect occupied CPS1."),
    synthesis(otc, 0.05 * U / T, source="Balance 1 U assembled matrix OTC."),
    degradation(otc, 0.05 / T, source="Borrow NAGS lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {
    # Restrict ATP after capture. Each retained C1N1 on CPS1
    # costs one ATP, each C1N1 delivered to OTC costs two.
    bound: 0 * U, message: 0 * U, engaged: 0 * U, active: 0 * U, otc: 1 * U,
    carbamoyl: 0 * U, ornithine: 0 * U, citrulline: 0 * U,
}
