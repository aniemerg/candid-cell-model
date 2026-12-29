"""PMID 23614004, Fig 5 and discussion. PDIR binds the CALR
P-domain. Assume mutually exclusive access with ERp57 for the
disulfide-bearing soluble UGGT2 return cohort. No extrapolation
to CANX. Test one intrachain reshuffling per productive encounter,
with no net redox change and no claim of native folding.

At fixed CALR and ERp57 vary accessible PDIR and compare ERp57
occupancy on CANX clients. Include one PDIR, CALR and Glc1Man9
client per ternary state. Both exits preserve the glucose.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_pdia3 import Access, LectinIsomerization, crt, cnx
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PdirRecruitment(LectinIsomerization):
    source = (
        "Full-length SPR Kd 16 µM cited in PMID 23614004. At the "
        "ERp57 assumption of 10 µM/U take 0.5/(U T) association "
        "and 0.8/T escape before turnover to match 1.6 U. Assume "
        "binding unchanged on loaded CALR and 1/T isomerization."
    )


free = cell.stock(cytosol, "er_available_pdia5", U)
held = cell.stock(cytosol, "er_pdia5_calr_glc1m9", U)
parts: tuple[Component, ...] = (
    Access(pool=free).named("pdir_availability"),
    Access(pool=held).named("pdir_resolution"),
    PdirRecruitment(lectin=crt.free, client=crt.held, enzyme=free, ternary=held,
                    released=cnx.after, association=0.5 / (U*T), escape=0.8 / T),
    synthesis(free, 0 * U/T, source="Optional luminal active PDIR input."),
    degradation(free, 0.05/T, source="Borrow 20 T ERp57 free lifetime."),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
