"""Q8TBC3. PMC4534006 reports SHKBP1 competition with
c-Cbl for CIN85 in human cells. Apply to a CIN85 site already
bearing endophilin A1 from l07_sh3gl2. Assume endophilin remains
attached during capture of SHKBP1 or EGFR-associated c-Cbl. Test
CIN85 recruitment before ubiquitin transfer. Release intact CBL
and EGFR for the existing reaction, without assuming that binding
alone suffices for receptor internalization or lysosome delivery.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l07_sh3gl2 import held
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_spry2 import engaged
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Cin85Selection(InhibitorBinding):
    source = (
        "Assume one functional recruitment site despite multiple "
        "SH3 domains. Use equal 1/(U T) capture and 0.5/T release "
        "as for SPRY2. Count both bound states in SH3GL2 totals, "
        "the CBL state also in EGFR and c-Cbl totals."
    )


free, blocked, recruited = (cell.stock(cytosol, name, U) for name in (
    "available_shkbp1", "shkbp1_cin85_sh3gl2", "egfr_cbl_cin85_sh3gl2",
))
parts: tuple[Component, ...] = (
    Cin85Selection(inhibitor=free, partner=held, bound=blocked).named("cin85_shkbp1"),
    Cin85Selection(inhibitor=engaged, partner=held, bound=recruited).named("cin85_cbl_egfr"),
    Access(pool=held).named("cin85_sh3gl2_access"),
    # l09_cbl_cin85 marks CIN85 in the recruited complex beside its release. One policy, here.
    Access(pool=recruited).named("egfr_cbl_cin85_sh3gl2_access"),
    Access(pool=free).named("shkbp1_access"),
    synthesis(free, 0 * U / T, source="Optional membrane-accessible SHKBP1 pulse."),
    degradation(free, 0.1 / T, source="Borrow c-Cbl 10 T free lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, blocked, recruited)}
