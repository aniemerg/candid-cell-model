"""Additional melanosomal SGSM2 competes for BLOC-3 products.
Compare VAMP7 return and later cargo delivery at equal GTP input.
Count each Rab across GDP and GTP. Each additional reset yields one
free phosphate. The basal BLOC-3 reset keeps phosphate implicit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l08_bloc3 import melanosome, rab32_gdp, rab32_gtp, rab38_gdp, rab38_gtp
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class MelanosomeGap(Component):
    source = (
        "O43147 PMID 26620560 mouse melanocytes, RUTBC1 GAP for "
        "RAB32 and RAB38. Select extra membrane-localized SGSM2 beyond "
        "l08_bloc3 pooled basal reset. Assume permissive RAB9 targeting "
        "and shared catalytic site with equal 1 U apparent affinities. "
        "Set maximal 2/T for one reset/T per GAP with either substrate "
        "alone at 1 U, matching BLOC-3 exchange scale. Assume immediate "
        "GDP-Rab extraction, water buffered. VAMP7 dependence remains "
        "the l08_bloc3 hypothesis."
    )
    enzyme: Stock = reads_amount(U)
    on32: Stock = reads_amount(U)
    on38: Stock = reads_amount(U)
    off32: Stock = reads_amount(U)
    off38: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(2 / T, nonnegative=True)
    _rate = turnover * enzyme / (1 * U + on32 + on38)
    reset32 = cycle(rate=_rate * on32, per_cycle=[move(1, on32, off32), form(1, pi)], publish_extent=True)
    reset38 = cycle(rate=_rate * on38, per_cycle=[move(1, on38, off38), form(1, pi)], publish_extent=True)


enzyme = cell.stock(melanosome, "active_sgsm2", U)
parts: tuple[Component, ...] = (
    Access(pool=rab32_gtp).named("rab32_reset_access"),
    Access(pool=rab38_gtp).named("rab38_reset_access"),
    MelanosomeGap(enzyme=enzyme, on32=rab32_gtp, on38=rab38_gtp, off32=rab32_gdp, off38=rab38_gdp,
                  pi=phosphate_c),
    synthesis(enzyme, 0 * U / T, source="Optional localized GAP pulse."),
    degradation(enzyme, 0.1 / T, source="Match BLOC-3 lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {enzyme: 0 * U}
