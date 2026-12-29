"""A finite GTP-loaded eRF3 cohort presents ETF1 to N6AMT1–TRMT112.

Reactome R-HSA-6800138 and PMID 18539146 motivate efficient Q185
methylation on the cytosolic eRF1:eRF3-GTP heterodimer. PMID 20606008
observed about 70% methylation in mammalian cells. That fraction does
not determine turnover here. Track a short interval before ribosome
engagement, so bound GTP stays with eRF3 through release and rebinding.

Assume JMJD4 requires unbound eRF1 but tolerates methylation, and
hydroxylation permits eRF3 association. Compare adding eRF3-GTP versus
none at equal SAM. Follow JMJD4 extent and SAM consumption. Count the
original eRF1 cohort across six states, eRF3 across free and both bound
states, and one SAH per methylated factor including double marks.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions import l10_jmjd4 as j
from runs.contributions.l07_kmt2a import sam, sah
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FactorPresentation(Component):
    source = (
        "Illustrative 1/T association at unit partner, 2 T residence "
        "without transfer and 1/T methylation at unit enzyme and 4 U SAM. "
        "Lump product dissociation with transfer. Assume 2/T free ETF1 "
        "access shared with JMJD4."
    )
    enzyme: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    hydroxy: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    bound_oh: Stock = reads_amount(U)
    methyl: Stock = reads_amount(U)
    both: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(bare, capacity=ceiling * bare, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    bind = cycle(rate=binding * partner * bare, per_cycle=[spend(1, partner), move(1, bare, bound)])
    bind_oh = cycle(rate=binding * partner * hydroxy, per_cycle=[spend(1, partner), move(1, hydroxy, bound_oh)])
    release = cycle(rate=off * bound, per_cycle=[form(1, partner), move(1, bound, bare)])
    release_oh = cycle(rate=off * bound_oh, per_cycle=[form(1, partner), move(1, bound_oh, hydroxy)])
    transfer = cycle(rate=activity * enzyme * donor * bound,
                     per_cycle=[move(1, donor, spent), move(1, bound, methyl), form(1, partner)], publish_extent=True)
    transfer_oh = cycle(rate=activity * enzyme * donor * bound_oh,
                        per_cycle=[move(1, donor, spent), move(1, bound_oh, both), form(1, partner)], publish_extent=True)


class SecondMark(Component):
    source = "Borrow l10_jmjd4 per-site kinetics and oxygen allocation for Q185-methylated ETF1."
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * U * T), nonnegative=True)
    modify = cycle(rate=activity * enzyme * substrate * keto * oxygen,
                   per_cycle=[move(1, substrate, product), spend(1, oxygen), spend(1, keto),
                              form(1, acid), form(1, gas)], publish_extent=True)


active, partner, bound, bound_oh, methyl, both = (
    cell.stock(cytosol, name, U) for name in (
        "active_n6amt1_trmt112", "erf3_gtp", "erf3_gtp_erf1", "erf3_gtp_oh_erf1",
        "methyl_erf1", "methyl_hydroxy_erf1",
    )
)
presentation = FactorPresentation(enzyme=active, partner=partner, bare=j.free, hydroxy=j.modified,
                                  bound=bound, bound_oh=bound_oh, methyl=methyl, both=both, donor=sam, spent=sah)
oxidation = SecondMark(enzyme=j.active, substrate=methyl, product=both, oxygen=j.oxygen,
                       keto=j.keto, acid=j.succinate, gas=j.gas)
supply = synthesis(active, 0.05 * U / T, source="Assume steady assembly at 1 U active heterodimer.")
loss = degradation(active, 0.05 / T, source="Borrow JMJD4 20 T lifetime.")
parts: tuple[Component, ...] = (presentation, oxidation, supply, loss)
start: dict[Stock, Quantity] = {
    active: 1 * U, partner: 0 * U, bound: 0 * U, bound_oh: 0 * U, methyl: 0 * U, both: 0 * U,
}
