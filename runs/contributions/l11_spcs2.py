"""Additional SPC assembly from a finite SPCS2 translation pulse.

At fixed SEC11A/C and SPCS1/3 compare CDH1 cleavage, glycan demand
and Sec61 occupancy. Count one SPCS2 in each new active complex.
Existing l06_cdh1_spc owns basal replacement, active loss and CDH1
cleavage. Include that background supply in the subunit balance.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l06_secretory as entry, translation as tr
from runs.contributions.l01_exoc3 import ExocystCompletion
from runs.contributions.l06_cdh1_spc import active
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class SpcsInsertion(entry.LuminalTransit):
    source = (
        "Q15005 multipass ER SPCS2. Approximate targeting and membrane "
        "insertion by 1/(U² T) loading and one Sec61 and ribosome for "
        "1 T as for EMC6. Product remains membrane-bound."
    )


class SpcAssembly(ExocystCompletion):
    source = (
        "PMID 34388369 human SPC cryo-EM and proteomics. Count one "
        "SPCS1, SPCS2 and SPCS3 with either SEC11A or SEC11C. "
        "Assume matched SPCS1/3 allotments without a prescribed "
        "assembly order. Borrow 1/(U T) stable subunit pairing, "
        "equal for both catalytic chains. No SPCS2-alone cleavage."
    )


message, inactive, busy, two, partners, trio, a, c = states = tuple(cell.stock(cytosol, name, U) for name in (
    "spcs2_mrna", "inactive_spcs2_mrna", "spcs2_sec61_80s", "er_free_spcs2",
    "er_spcs1_spcs3_sets", "er_spcs1_2_3_sets", "er_free_sec11a", "er_free_sec11c"))
parts: tuple[Component, ...] = (
    tr.MessageDecay(message=message, inactive=inactive).named("spcs2_decay"),
    SpcsInsertion(template=message, channel=entry.site, ribosome=entry.free, complex_=busy, lumen=two),
    Access(pool=two).named("spcs2_assembly_or_loss"),
    Access(pool=trio).named("spc_catalytic_choice"),
    SpcAssembly(precursor=two, partner=partners, complete=trio).named("spc_accessories"),
    SpcAssembly(precursor=trio, partner=a, complete=active).named("spc_sec11a"),
    SpcAssembly(precursor=trio, partner=c, complete=active).named("spc_sec11c"),
    degradation(two, 0.2 / T, source=(
        "Assume 5 T orphan lifetime. PMID 29449567 Data 2 row 4560 hepatocyte totals "
        "163.084 and 163.638 h cannot fix the lifetime of free subunit in T."
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
