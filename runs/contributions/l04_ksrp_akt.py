"""R-HSA-450499, PMID 19198587. Structural and localization evidence
supports pS193-dependent 14-3-3 zeta recognition and nuclear retention
of KSRP. Use the AKT1-active pulse already available to BRF1. Resolve
only the free, unmodified substrate and assume rapid YWHAZ exchange
during capture, including import in the association delay. Exclude
modified KSRP from fresh cytosolic decay commitments for this short
pulse. Model a retained population without claiming a permanent complex.

Compare pT692 and pS193 partition and FOXO3 export at fixed p38 with
0 vs 1 U active AKT. Count one phosphate per modified factor including
nuclear complexes. Count each complex once in the YWHAZ balance too.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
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
        rate=association * phospho * carrier,
        per_cycle=[spend(1, phospho), spend(1, carrier), form(1, retained)],
        publish_extent=True,
    )


phospho = cell.stock(cytosol, "khsrp_ps193", U)
retained = cell.stock(nucleus, "khsrp_ps193_ywhaz", U)
parts: tuple[Component, ...] = (
    KsrpPartition(enzyme=akt.active, free=k.factor, phospho=phospho, carrier=fox.ywhaz,
                  retained=retained, atp=energy.atp_c, adp=energy.adp_c),
)
start: dict[Stock, Quantity] = {phospho: 0 * U, retained: 0 * U}
