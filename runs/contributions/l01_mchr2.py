"""Couple one MCH pulse to the PLC-beta already used by BDKRB2.

For B and M occupied receptors and K = 1 U, assume total engaged PLC
fraction (B + M)/(K + B + M). The existing BDKRB2 rule already requests
B/(K + B). Add only the difference K*M/((K+B)*(K+B+M)). Its extent is
incremental demand, not attribution of individual cleavage events. Keep
the common activity parameter and lipid allocation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l05_bdkrb2 as b
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MchResponse(Component):
    source = (
        "Q969V1 596977 IDA. PMID 11459838, MCH-dependent inositol "
        "phosphate production in cells expressing human MCHR2. Assume "
        "one ligand per receptor and equal PLC efficacy to BDKRB2 "
        "with G-protein cycling implicit. Use a 1 T capture time at "
        "unit ligand and 2 T dwell as in l05_bdkrb2. No renewal during "
        "the pulse. External ligand indexed at the cytosolic interface."
    )
    receptor: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    other: Stock = reads_amount(U)
    plc: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    dag: Stock = reads_amount(U)
    ip3: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    departure = parameter(0.5 / T, nonnegative=True)
    bind = cycle(
        rate=capture * receptor * ligand,
        per_cycle=[spend(1, receptor), spend(1, ligand), form(1, engaged)],
    )
    release = cycle(
        rate=departure * engaged,
        per_cycle=[spend(1, engaged), form(1, receptor), form(1, ligand)],
    )
    _extra = engaged / (1 * U + other + engaged) * (1 * U) / (1 * U + other)
    cleave = cycle(
        rate=b.response.activity * plc * lipid * _extra,
        per_cycle=[spend(1, lipid), form(1, dag), form(1, ip3)], publish_extent=True,
    )


free = cell.stock(cytosol, "surface_mchr2", U)
ligand = cell.stock(cytosol, "outside_mch", U)
bound = cell.stock(cytosol, "mch_mchr2", U)
route = MchResponse(
    receptor=free, ligand=ligand, engaged=bound, other=b.occupied, plc=b.plc,
    lipid=b.pip2, dag=b.dag, ip3=b.ip3,
)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {free: 1 * U, ligand: 0 * U, bound: 0 * U}
