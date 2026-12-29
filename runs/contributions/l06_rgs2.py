"""Cytosolic RGS2 pulse. Compare reloading of spent eIF2 and GTP use
with matched total decamers. Count phospho-eIF2-bound, RGS2-bound and
available decamers once each. Keep the basal implicit exchange separate.
"""
from cellmodel import Component, Quantity, Stock, U, T, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import eif2b
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ExchangeInhibition(Component):
    source = (
        "PMID 19736320, RGS2 binds epsilon and impairs eIF2 recycling "
        "independently of G protein regulation. Limit to the cytosolic "
        "RGS2 fraction. Assume one occupied epsilon excludes the whole "
        "decamer from exchange and phospho-eIF2 binding as a maximum "
        "inhibition case. No change in assembly. Borrow eIF2B subunit "
        "encounter at unit pools and assume a 2 T residence."
    )
    inhibitor: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    engage = cycle(rate=binding * enzyme * inhibitor,
                   per_cycle=[move(1, enzyme, complexed), spend(1, inhibitor)], publish_extent=True)
    detach = cycle(rate=release * complexed, per_cycle=[move(1, complexed, enzyme), form(1, inhibitor)])


free = cell.stock(cytosol, "cytosolic_rgs2", U)
bound = cell.stock(cytosol, "rgs2_eif2b_decamer", U)
parts: tuple[Component, ...] = (
    ExchangeInhibition(inhibitor=free, enzyme=eif2b, complexed=bound),
    Access(pool=free).named("cytosolic_rgs2_access"),
    synthesis(free, 0 * U / T, source="Optional cytosol-directed RGS2 input."),
    degradation(free, 0.1 / T, source="Borrow 10 T free eIF2B lifetime, with protection on binding."),
)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
