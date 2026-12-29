"""PMID 9543386 C-TAK1 phosphorylation of human CDC25C Ser216
and 14-3-3 binding. Compare nuclear CDC25C arrival and recovery of
WEE1-inhibited CDK1 across MARK3 input at fixed translation. Each
retained CDC25C occupies one shared YWHAZ binding unit. Count one
phosphate on free marked and retained chains until exposed reset.

Use the existing MITF MARK3 and YWHAZ scales as assumptions, with
YWHAZ as a family proxy. Require reset before import and omit loss
of marked chains during this transient delay. No cell-cycle switch.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l04_foxo3 import ywhaz
from runs.contributions.l05_mark3_mitf import enzyme, MitfReset
from runs.contributions.l05_mitf_gsk import MitfKinase
from runs.contributions.l05_mitf_ywha import AdapterBinding
from runs.contributions.l06_wee1 import product, atp_c, adp_c, phosphate_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Cdc25Mark(MitfKinase):
    source = "P27448 RHEA:17989, PMID 9543386. Borrow MITF unit-input 1/T transfer."


marked = cell.stock(cytosol, "cdc25c_ps216", U)
bound = cell.stock(cytosol, "cdc25c_ps216_ywhaz", U)
parts: tuple[Component, ...] = (
    Cdc25Mark(enzyme=enzyme, before=product, after=marked, atp=atp_c, adp=adp_c),
    AdapterBinding(factor=marked, vacant=ywhaz, bound=bound).named("cdc25c_ywhaz"),
    MitfReset(marked=marked, free=product, pi=phosphate_c).named("cdc25c_reset"),
    Access(pool=marked).named("cdc25c_ps216_access"),
)
start: dict[Stock, Quantity] = {marked: 0 * U, bound: 0 * U}
