"""Rac-dependent surface PI phosphorylation after SCP2 or Sac2 delivery.

At equal kinase total compare SNX9 recruitment via PI3KC2alpha after
a Rac1 pulse. Count soluble and recruited kinase together. Each lipid
conversion spends one ATP and adds one phosphate to the PI backbone.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, proportional, reads_amount, share
from runs.contributions.l05_orp6 import pm_pi4p
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l11_armus import rac
from runs.contributions.l11_scp2 import surface
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class RacRecruitment(Component):
    source = (
        "Q8TCG2 RHEA:19877 PMID 12324459 Rac-dependent translocation, "
        "microsomal kinase 16 times as active as cytosolic enzyme. "
        "Neglect weak soluble activity on surface PI. Assume indirect "
        "recruitment at 1/T per unit Rac1-GTP, 2 T residence. Borrow "
        "PI4KA unit transfer scale and 2/T access to PI and kinase. "
        "Buffered Mg and protons."
    )
    signal: Stock = reads_amount(U)
    soluble: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(lipid, capacity=limit * lipid, grant=proportional)
    availability = share(soluble, capacity=limit * soluble, grant=proportional)
    recruit = flow(source=soluble, target=recruited, rate=binding * signal * soluble)
    leave = flow(source=recruited, target=soluble, rate=release * recruited)
    transfer = cycle(rate=activity * recruited * lipid * atp,
                     per_cycle=[move(1, lipid, product), move(1, atp, adp)], publish_extent=True)


free = cell.stock(cytosol, "soluble_pi4k2b", U)
active = cell.stock(cytosol, "pm_active_pi4k2b", U)
parts: tuple[Component, ...] = (
    RacRecruitment(signal=rac, soluble=free, recruited=active, lipid=surface,
                   product=pm_pi4p, atp=atp_c, adp=adp_c),
    synthesis(free, 0 * U / T, source="Optional soluble kinase pulse."),
    degradation(free, 0.1 / T, source="Borrow PI4KA 10 T lifetime, protected during recruitment."),
)
start: dict[Stock, Quantity] = {free: 0 * U, active: 0 * U}
