"""R-HSA-9932189, PMID 31831667 human OST-A. One OSTC/DC2
with one STT3A:OST4 pair forms subcomplex II. Allow early capture
as an alternative to late DC2 docking on the completed core.
Reserve the same RPN2:DAD1:DDOST and RPN1:TMEM258 modules once
per complex. Ordering of module association is illustrative.

At fixed OSTC, limiting DDOST can retain DC2 before core completion.
Compare KCP2 recruitment and CDH1 glycan transfer. Count one DC2
and one catalytic pair in both waiting states and downstream OST-A.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_ddost import OstDock, branch_a, triple
from runs.contributions.l02_krtcap2 import dc2, intermediate
from runs.contributions.l02_rpn1 import pair
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EarlyDcTwo(OstDock):
    source = "Assume stable ER subcomplex docking at 1/(U T), matching later DC2 capture."


second = cell.stock(cytosol, "er_stt3a_ost4_ostc", U)
waiting = cell.stock(cytosol, "er_ost_a_subcomplex_ii_iii", U)
parts: tuple[Component, ...] = (
    Access(pool=branch_a).named("ost_a_pair_choice"),
    EarlyDcTwo(subunit=dc2, partners=branch_a, channel=second).named("ost_a_subcomplex_ii"),
    EarlyDcTwo(subunit=triple, partners=second, channel=waiting).named("ost_a_early_iii"),
    EarlyDcTwo(subunit=pair, partners=waiting, channel=intermediate).named("ost_a_late_i"),
)
start: dict[Stock, Quantity] = {second: 0 * U, waiting: 0 * U}
