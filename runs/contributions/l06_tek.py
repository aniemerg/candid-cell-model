"""An optional short pulse of active surface Tie2 assemblies.

Compare equal initially stimulated receptor sets with and without tail
phosphorylation. Follow p85 recruitment, SYNJ2 and PLC competition. Count
receptor across all three states and one PI3K per docked receptor.
PIP3 retains the PIP2 lipid backbone and one additional phosphate.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_bdkrb2 import pip2
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Tie2Signal(Component):
    source = (
        "Q02763 row 365273 (IDA). PMC108997, Tie2 kinase constructs and "
        "endothelial lysates, phosphotyrosine-dependent p85 recruitment "
        "and PI3K activity. Count one accessible tail per active receptor "
        "assembly. Phosphorylation within the assembly retains the kinase. "
        "Assume rapid p85-p110 docking and lipid kinase activity only while "
        "bound. No class III PI3K substitution. End before receptor turnover, "
        "tail dephosphorylation or PIP3 clearance."
    )
    stimulated: Stock = reads_amount(U)
    phosphorylated: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activation = parameter(1 / (U * T), nonnegative=True)
    association = parameter(2 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    conversion = parameter(1 / (U * U * T), nonnegative=True)
    modify = cycle(
        rate=activation * stimulated * atp,
        per_cycle=[move(1, stimulated, phosphorylated), move(1, atp, adp)], publish_extent=True,
    )
    bind = cycle(
        rate=association * mobile * phosphorylated,
        per_cycle=[spend(1, mobile), move(1, phosphorylated, docked)],
    )
    detach = cycle(
        rate=release * docked,
        per_cycle=[form(1, mobile), move(1, docked, phosphorylated)],
    )
    signal = cycle(
        rate=conversion * docked * lipid * atp,
        per_cycle=[move(1, lipid, product), move(1, atp, adp)], publish_extent=True,
    )


stimulated = cell.stock(cytosol, "active_surface_tek", U)
phosphorylated = cell.stock(cytosol, "phosphorylated_tek", U)
mobile = cell.stock(cytosol, "available_p85_p110", U)
docked = cell.stock(cytosol, "tek_p85_p110", U)
pip3 = cell.stock(cytosol, "surface_pi345p3", U)
path = Tie2Signal(stimulated=stimulated, phosphorylated=phosphorylated, mobile=mobile, docked=docked,
                  lipid=pip2, product=pip3, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (path,)
# Stable complexes, synthetic binding half point 0.25 U at the initial
# mobile kinase amount. Transfer times of 1 T at unit inputs.
start: dict[Stock, Quantity] = {
    stimulated: 0 * U, phosphorylated: 0 * U, mobile: 0.25 * U, docked: 0 * U, pip3: 0 * U,
}
