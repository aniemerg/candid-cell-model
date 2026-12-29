"""CPX-5621, human OST structures PMID 31831667. One STT3A
and one OST4 supply the catalytic pair. Use the sequential
RPN2:DAD1 then DDOST route in l02_ddost for both OST branches.
That module owns free DDOST turnover and competition for the
trimer. KCP2 occupancy is specific to the l02_krtcap2 cohort.

Replace a preloaded pair by matched free subunits. Limiting OST4
can divert trimer to OST-B, changing donor transfer on CDH1 and
post-insertion rescue. Count one STT3A throughout pair, remainder,
core, adaptor and translocon states, allowing for free and intact
losses. ER membrane stocks use the existing cytosol index.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_ddost import OstDock, branch_a as pair, dad1, rpn2
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


stt3a = cell.stock(cytosol, "er_stt3a", U)
ost4 = cell.stock(cytosol, "er_ost4", U)
# PMID 29449567 primary hepatocyte total STT3A half-lives 261.05
# and 289.025 h, DAD1 185.685 and 184.896 h. Neither calibrates
# unassembled loss in model T. Borrow the free RPN1 timescale.
parts: tuple[Component, ...] = (
    OstDock(subunit=stt3a, partners=ost4, channel=pair).named("ost_a_catalytic_pair"),
    *(part for label, subunit in (("dad1", dad1), ("rpn2", rpn2),
                                 ("stt3a", stt3a), ("ost4", ost4)) for part in (
        Access(pool=subunit).named("ost_" + label + "_access"),
        synthesis(subunit, 0 * U / T, source="Optional ER membrane delivery."),
        degradation(subunit, 0.05 / T, source="Borrow free RPN1 20 T lifetime."),
    )),
)
start: dict[Stock, Quantity] = {stt3a: 0 * U, ost4: 0 * U}
