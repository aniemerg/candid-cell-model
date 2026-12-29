"""CPX-989 Description and doi:10.1128/MMBR.64.2.435-459.2000
describe stronger nucleosomal H3K14 than H4K8 acetylation. Treat
the CPX-989 preparation as a separately supplied active complex,
excluding KAT2B already in CPX-6802. Multiplicities remain unresolved.
Track four sites per mark as for SAGA H3K9, without inferring co-occurrence.
Assume a fivefold preference to encode the qualitative ordering, with
a combined request of 0.6 U/T at 1 U enzyme and 1 U shared donor.
At low donor both routes compete with the existing SAGA writers.
No erasure over the pulse."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l07_saga import acetyl_coa, coa


class PcafNucleosomes(Component):
    source = __doc__
    enzyme: Stock = reads_amount(U)
    h3: Stock = reads_amount(U)
    h3ac: Stock = reads_amount(U)
    h4: Stock = reads_amount(U)
    h4ac: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    strong = parameter(0.125 / (U * U * T), nonnegative=True)
    weak = parameter(0.025 / (U * U * T), nonnegative=True)
    mark_h3 = cycle(
        rate=strong * enzyme * h3 * donor,
        per_cycle=[spend(1, h3), spend(1, donor), form(1, h3ac), form(1, coa)],
        publish_extent=True,
    )
    mark_h4 = cycle(
        rate=weak * enzyme * h4 * donor,
        per_cycle=[spend(1, h4), spend(1, donor), form(1, h4ac), form(1, coa)],
        publish_extent=True,
    )


enzyme = cell.stock(nucleus, "active_cpx989", U)
h3 = cell.stock(nucleus, "h3k14_free", U)
h3ac = cell.stock(nucleus, "h3k14_ac", U)
h4 = cell.stock(nucleus, "h4k8_free", U)
h4ac = cell.stock(nucleus, "h4k8_ac", U)
reaction = PcafNucleosomes(
    enzyme=enzyme,
    h3=h3,
    h3ac=h3ac,
    h4=h4,
    h4ac=h4ac,
    donor=acetyl_coa,
    coa=coa,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (enzyme,) for process in (
        synthesis(enzyme, 0.1 * U / T, source="Assume balanced supply at 1 U active enzyme."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    enzyme: 1 * U,
    h3: 4 * U,
    h3ac: 0 * U,
    h4: 4 * U,
    h4ac: 0 * U,
}
