"""R-HSA-450499, PMID 19198587. Structural and localization evidence
supports pS193-dependent 14-3-3 zeta recognition and nuclear retention
of KSRP. Use the AKT1-active pulse already available to BRF1. Resolve
only the free, unmodified substrate and resolve nuclear YWHAZ exchange
after import (R-HSA-450620). Assume equal 1 T exchange times for
free S193-phosphorylated KSRP in both directions, with 2 T mean
retention by YWHAZ as for YWHAB. Compare matched kinase and varied
YWHAZ for nuclear versus cytosolic phospho-KSRP. Exclude
modified KSRP from fresh cytosolic decay commitments for this short
pulse. Model a retained population without claiming a permanent complex.

Compare pT692 and pS193 partition and FOXO3 export at fixed p38 with
0 vs 1 U active AKT. Count one phosphate per modified factor including
nuclear complexes. Count each complex once in the YWHAZ balance too.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l04_brf1_akt as akt, l04_foxo3 as fox, l04_ksrp as k
from runs.contributions import l10_exchange as energy
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class KsrpPartition(Component):
    source = "Assume one T each for modification and import at unit partners as for p38 and YWHAB capture."
    enzyme: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    phospho: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(imported, capacity=ceiling * imported, grant=proportional)
    enter = flow(source=phospho, target=imported, rate=transit * phospho)
    leave = flow(source=imported, target=phospho, rate=transit * imported)
    retained: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    association = parameter(1 / (U * T), nonnegative=True)
    modify = cycle(
        rate=activity * enzyme * free * atp,
        per_cycle=[spend(1, free), spend(1, atp), form(1, adp), form(1, phospho)],
        publish_extent=True,
    )
    sequester = cycle(
        rate=association * imported * carrier,
        per_cycle=[spend(1, imported), spend(1, carrier), form(1, retained)],
        publish_extent=True,
    )


    dissociate = cycle(
        rate=off * retained,
        per_cycle=[spend(1, retained), form(1, imported), form(1, carrier)],
    )


imported = cell.stock(nucleus, "khsrp_ps193", U)
phospho = cell.stock(cytosol, "khsrp_ps193", U)
retained = cell.stock(nucleus, "khsrp_ps193_ywhaz", U)
parts: tuple[Component, ...] = (
    KsrpPartition(enzyme=akt.active, free=k.factor, phospho=phospho, carrier=fox.ywhaz,
                  imported=imported, retained=retained, atp=energy.atp_c, adp=energy.adp_c),
)
start: dict[Stock, Quantity] = {imported: 0 * U, phospho: 0 * U, retained: 0 * U}
