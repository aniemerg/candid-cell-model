"""Q6PKX4, PMID 15286081. Transfer RET pY1062 PTB docking and
Src-dependent DOK6 marking from the GDNF-responsive neuronal model.
Use conventional SRC from the shared N1-skipped message. Select a
fraction competent for local signaling, without declaring neuronal
splice variants inactive. Hold residual Src activation implicit.

Compare DOK6 marking and the existing free RET to RAF relay with
matched GDNF and varying SRC translation. One effective contact per
receptor pair. Test steric exclusion of concurrent adaptor signaling
as a limiting case. A marked adaptor leaves the docking cohort until
reset beyond this pulse. No specific neurite response inferred.
Count every occupied complex as one GDNF dimer, two GFRA1, two RET
and one DOK6. One further phosphate per marked adaptor.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l04_hnrnpf import targets
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_gdnf import signaling, atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RetDokSix(Component):
    source = (
        "Assume DOK5 1 T unit encounters and 2 T adaptor residence. "
        "Track one representative C-terminal tyrosine. Pool phosphate "
        "transfer and release, with no affinity change imposed before transfer."
    )
    receptor: Stock = reads_amount(U)
    adapter: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    dock = cycle(rate=bind * receptor * adapter,
                 per_cycle=[move(1, receptor, occupied), spend(1, adapter)])
    escape = cycle(rate=off * occupied,
                   per_cycle=[move(1, occupied, receptor), form(1, adapter)])
    mark = cycle(rate=transfer * kinase * occupied * atp,
                 per_cycle=[move(1, occupied, receptor), form(1, marked), move(1, atp, adp)],
                 publish_extent=True)


engaged, src, free, bound, marked = states = tuple(cell.stock(cytosol, name, U) for name in (
    "src_skip_n1_ribosomes", "ret_accessible_src", "available_dok6", "gdnf_ret_dok6", "py_dok6",
))
parts: tuple[Component, ...] = (
    tr.Translation(message=targets["skip_n1"][2], free=tr.free, engaged=engaged, product=src).named("src_for_ret"),
    RetDokSix(receptor=signaling, adapter=free, occupied=bound, kinase=src, marked=marked, atp=atp_c, adp=adp_c),
    Access(pool=bound).named("dok6_ret_exit"),
    Access(pool=free).named("dok6_docking_access"),
    synthesis(free, 0 * U/T, source="Optional unmarked adaptor input."),
    degradation(free, 0.05/T, source="Assume 20 T free adaptor lifetime."),
    degradation(src, 0.1/T, source="Assume local Src activity lasts 10 T before loss."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
