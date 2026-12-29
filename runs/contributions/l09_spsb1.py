"""Q96BD6. PMID 26032413 supports SPSB1 recognition of TGFBR2
and SOCS box-dependent turnover. Select the CUL5 form. PMID 1333888
supports heteromeric receptor signaling. Assume ligand permissive
for the optional type II cohort and track one accessible chain per
unit. Compare SMAD2 dual phosphorylation at fixed resting TGFBR1
and variable SPSB1. Only TGFBR2 is a ligase client here.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l09_socs2 import ElonginExchange, pair, core, Recognition, donor
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_tgfbr1 import active, atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis


class TypeTwoSignal(Component):
    source = (
        "Assume rapid receptor association, one effective priming "
        "phosphate per type I chain, unit-input 1 T transfer. Assume "
        "only available type II chains signal. Follow tagged receptors "
        "to residual equivalents after 4 T on the TGFBR1 lifetime "
        "scale. Keep tag attached and downstream machinery unresolved."
    )
    kinase: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    residual: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    turnover = parameter(0.25 / T, nonnegative=True)
    signal = cycle(rate=transfer * kinase * resting * atp,
                   per_cycle=[move(1, resting, active), move(1, atp, adp)], publish_extent=True)
    remove = flow(source=tagged, target=residual, rate=turnover * tagged)


adaptor, module, ligase, kinase, resting, held, tagged, residual = (
    cell.stock(cytosol, name, U) for name in (
        "free_spsb1", "spsb1_elob_eloc", "active_crl5_spsb1", "accessible_surface_tgfbr2",
        "resting_surface_tgfbr1", "spsb1_tgfbr2", "tagged_tgfbr2", "retired_tgfbr2",
    )
)
# Include held in ligase, elongin B/C, CUL5 and type II totals.
# Count one type I phosphate through active receptor retirement.
parts: tuple[Component, ...] = (
    ElonginExchange(pair=pair, partner=adaptor, complexed=module).named("spsb1_bc"),
    ElonginExchange(pair=module, partner=core, complexed=ligase).named("spsb1_cul5"),
    Recognition(free=ligase, client=kinase, complexed=held, donor=donor,
                tagged=tagged).named("spsb1_tgfbr2"),
    TypeTwoSignal(kinase=kinase, resting=resting, active=active, atp=atp_c,
                  adp=adp_c, tagged=tagged, residual=residual),
    *(Access(pool=p).named("spsb1_" + label + "_access")
      for p, label in ((module, "bc"), (ligase, "ligase"), (held, "held"))),
    synthesis(kinase, 0 * U / T, source="Optional TGFBR2 cohort. SPSB1 supplies explicit loss."),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (adaptor, module, ligase, kinase, resting, held, tagged, residual)
}
