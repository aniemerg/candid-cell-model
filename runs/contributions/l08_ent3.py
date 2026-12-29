"""Human-GEM MAR07718. Complete l03_slc29a3's export-only limit.
Q9BZD2 lists 2020 µM apparent uridine Km at pH 5.5. PMID 28729424
supports acid gating without proton cotransport. Assume the same
effective binding scale on both sides at 1 mM/U and equal volumes.
Assume reversibility for the lysosomal fraction only.

MAR07729. J Exp Med 220:e20230054 reports lysosomal
guanosine accumulation in mouse Slc29a3 deficiency. Assume
direct transport in human lysosomes with the uridine scale as a
placeholder. Compare cytosolic PNP substrate as luminal uridine
increases. Track each nucleoside independently across both faces.

MAR01466. PMID 15701636 supports human ENT3 lysosomal
localization and broad nucleoside transport. Use inosine per GEM
with the uridine scale as for guanosine. Compare PNP supply with
varying lysosomal acid after ADA2 release and ENT1 uptake. Count
the purine in free inosine on both sides and hypoxanthine after
cleavage, excluding direct ENT3 transport of that base.

Compare UCK1 salvage after CNT1 entry as acid availability varies.
Without other reactions, total free uridine stays fixed and net
transport reverses when the two amounts cross. Keep ENT3 turnover
and its published outward total under l03_slc29a3 ownership.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, flow, parameter, reads_amount, reads_flow
from runs.contributions.l03_slc29a3 import active, lumen, release, uridine
from runs.contributions.l01_pnp import guanosine
from runs.contributions.l08_zinc import acid, lysosome
from runs.contributions.l09_ada2 import inside as inosine
from runs.nuclear_inventory import cell


class UridineEquilibration(Component):
    source = (
        "Symmetric occupancy in both directions. Assume half activation "
        "at 1 U acid and normalize to the 2 U starting acid level, without "
        "estimating pH. Match 0.1/(U T) dilute ENT3 slope in both directions."
    )
    carrier: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    acidity: Stock = reads_amount(U)
    original: Flow = reads_flow(U / T)
    guo_l: Stock = reads_amount(U)
    guo_c: Stock = reads_amount(U)
    ino_l: Stock = reads_amount(U)
    ino_c: Stock = reads_amount(U)
    half = parameter(2.02 * U, within=(0.001, 1000))
    slope = parameter(0.1 / (U * T), nonnegative=True)
    _gate = 1.5 * acidity / (1 * U + acidity) * half / (half + local + cyt + ino_l + ino_c + guo_l + guo_c)
    ino_out = flow(source=ino_l, target=ino_c, rate=slope * carrier * ino_l * _gate, publish_total=True)
    ino_in = flow(source=ino_c, target=ino_l, rate=slope * carrier * ino_c * _gate, publish_total=True)
    guo_out = flow(source=guo_l, target=guo_c, rate=slope * carrier * guo_l * _gate, publish_total=True)
    guo_in = flow(source=guo_c, target=guo_l, rate=slope * carrier * guo_c * _gate, publish_total=True)
    outward = control(target=original, replace=original.baseline * _gate)
    inward = flow(source=cyt, target=local, rate=slope * carrier * cyt * _gate, publish_total=True)


ino = cell.stock(lysosome, "free_inosine", U)
guo = cell.stock(lysosome, "free_guanosine", U)
route = UridineEquilibration(carrier=active, local=lumen, cyt=uridine, acidity=acid,
                            original=release.export, guo_l=guo, ino_l=ino, ino_c=inosine,
                            guo_c=guanosine)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {guo: 0 * U, ino: 0 * U}
