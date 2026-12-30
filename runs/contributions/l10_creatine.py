"""An MCT12-positive cohort exchanges creatine with a finite adjacent bath.

Track bath + cytosol + phosphocreatine. At low ATP relative to ADP, added
creatine need not cause much charging. Follow both accepted kinase extents
and their difference as ATP usage changes. The rate ratio below describes
unconstrained requests only, since other components share ATP and ADP.
Synthetic colocalization of MCT12 and CKB, no tissue expression inference.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MCT12Transport(Component):
    source = (
        "R03 Q6ZSM3 GO:0005308 IDA 499731–3. PMID 23578822, human MCT12 "
        "in oocytes, uptake Km 567.4 micromolar independent of Na and Cl. "
        "Assume equal volumes, 1 mM per U on both sides and symmetric "
        "facilitated diffusion with a common carrier denominator. Ignore "
        "guanidinoacetate. Synthetic maximum turnover one per T."
    )
    carrier: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(0.5674 * U, within=(0.001, 1000))
    limit = parameter(2 / T, nonnegative=True)
    allocation = share(free, capacity=limit * free, grant=proportional)
    uptake = flow(source=bath, target=free, rate=turnover * carrier * bath / (bath + free + half),
                  publish_total=True)
    export = flow(source=free, target=bath, rate=turnover * carrier * free / (bath + free + half),
                  publish_total=True)


class CreatineBuffer(Component):
    source = (
        "Borrow apparent ATP*creatine/(ADP*phosphocreatine) ratio 166, "
        "Lawson and Veech 1979 doi:10.1016/S0021-9258(18)50400-2, "
        "pH 7, 38 C, 1 mM free Mg. Assume common volume and unsaturated "
        "cytosolic kinase, 1 T discharge time at unit ADP and enzyme."
    )
    enzyme: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    discharge = parameter(1 / (U * U * T), nonnegative=True)
    ratio = parameter(166, within=(0.001, 10000))
    store = cycle(
        rate=discharge * enzyme * free * atp / ratio,
        per_cycle=[spend(1, free), spend(1, atp), form(1, charged), form(1, adp)],
        publish_extent=True,
    )
    recover = cycle(
        rate=discharge * enzyme * charged * adp,
        per_cycle=[spend(1, charged), spend(1, adp), form(1, free), form(1, atp)],
        publish_extent=True,
    )


outside = cell.stock(cytosol, "creatine_outside", U)
creatine = cell.stock(cytosol, "creatine", U)
phosphocreatine = cell.stock(cytosol, "phosphocreatine", U)
mct12 = cell.stock(cytosol, "surface_mct12", U)
ckb = cell.stock(cytosol, "active_ckb", U)
carrier = MCT12Transport(carrier=mct12, bath=outside, free=creatine)
kinase = CreatineBuffer(enzyme=ckb, free=creatine, charged=phosphocreatine, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    carrier, kinase,
    *(part for enzyme in (mct12, ckb) for part in (
        synthesis(enzyme, 0.05 * U / T, source="Assume balanced supply including localization."),
        degradation(enzyme, 0.05 / T, source="Assume slow mean turnover time 20 T."),
    )),
)
# Synthetic pulse begins entirely in the bath, indexed under cytosol as in l08_trarg1.
start: dict[Stock, Quantity] = {
    mct12: 1 * U, ckb: 1 * U, outside: 1 * U, creatine: 0 * U, phosphocreatine: 0 * U,
}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=mct12).named("bl_l10_creatine_mct12_access"),
)
