"""Q04756 R-HSA-6800299 PMID 8226803. Keep active extracellular
HGF activator separate from circulating zymogen. One hydrolysis gives
one active disulfide-linked HGF unit. Only that product enters the
shared MET and SRPX2 pulse. Ignore low-activity precursor contacts.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_srpx2 import hgf
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class HgfConversion(Component):
    source = (
        "Borrow surface MET unit encounter and 2 T residence without "
        "cleavage. Assume 1/T productive cleavage, water buffered."
    )
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=binding * enzyme * precursor,
                 per_cycle=[move(1, precursor, held), spend(1, enzyme)])
    detach = cycle(rate=off * held, per_cycle=[move(1, held, precursor), form(1, enzyme)])
    process = cycle(rate=turnover * held,
                    per_cycle=[move(1, held, product), form(1, enzyme)], publish_extent=True)


active, precursor, held = states = tuple(
    cell.stock(cytosol, name, U) for name in ("external_active_hgfac", "external_pro_hgf", "hgfac_pro_hgf")
)
parts: tuple[Component, ...] = (
    HgfConversion(enzyme=active, precursor=precursor, held=held, product=hgf),
    Access(pool=active).named("hgfac_access"),
    Access(pool=held).named("hgfac_pro_hgf_access"),
    synthesis(active, 0 * U / T, source="Conditional processed HGFAC pulse."),
    degradation(active, 0.05 / T, source="Borrow free BMP1 lifetime."),
)
# Replace mature input by precursor. Compare MET phosphorylation
# at fixed SRPX2. Count held in both HGF and HGFAC totals.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
