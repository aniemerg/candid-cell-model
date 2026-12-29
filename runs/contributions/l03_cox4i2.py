"""Q96KJ9. Select an optional COX4I2-expressing cohort with
preformed complementary subunits. PMID 32075102 HEK293 isoform
comparison found about twice the respiratory oxygen p50 with
COX4I2 versus COX4I1. Borrow relative dependence only. No
conversion from kPa to U or assumption of tissue oxygen tension.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions import l03_timm23_sort as sort
from runs.contributions.l03_uqcrq import membrane_pulse
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_complex_iv import pet100, reduced_c, oxidized_c, oxygen, gradient
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class IsoformOxidation(Component):
    source = (
        "Match l10_complex_iv assembly and turnover. Scale its "
        "linear donor and O2 law by the ratio of Michaelis responses "
        "with midpoints 1 and 2 U. This assumes 1 U reference p50 "
        "and equal high-oxygen capacities. Use only over the local "
        "range of the original linear model. Buffer protons and water."
    )
    factor: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    recycled: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    drive: Stock = reads_amount(U)
    maturation = parameter(0.2 / (U * T), nonnegative=True)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    midpoint = parameter(1 * U, within=(0.001, 1000))
    _relative = (midpoint + acceptor) / (2 * midpoint + acceptor)
    assemble = flow(source=precursor, target=active, rate=maturation * factor * precursor)
    oxidize = cycle(rate=activity * _relative * active * donor * acceptor,
                    per_cycle=[spend(4, donor), spend(1, acceptor), form(4, recycled), form(4, drive)],
                    publish_extent=True)


cargo, bound, processed, leader, inserted, precursor, active = (
    cell.stock(matrix, "cox4i2_" + name, U) for name in (
        "ims", "sort_bound", "processed", "leader", "inserted", "iv_precursor", "active_iv",
    )
)
delivery, initial = membrane_pulse("cox4i2", cargo)
# Assume TIM23 lateral release with MPP processing as for COX4I1.
parts: tuple[Component, ...] = (
    *delivery,
    sort.SortEntry(free=sort.free, cargo=cargo, bound=bound, processed=processed,
                   inserted=inserted, partners=sort.partners, matched=precursor).named("cox4i2_sort"),
    sort.SortingCleavage(enzyme=sort.mpp, client=bound, processed=processed, leader=leader).named("cox4i2_cut"),
    Access(pool=sort.partners).named("cox4_isoform_access"),
    IsoformOxidation(factor=pet100, precursor=precursor, active=active, donor=reduced_c,
                     recycled=oxidized_c, acceptor=oxygen, drive=gradient),
    degradation(active, 0.2 / T, source="Match free COX4I1 oxidase lifetime."),
)
# At equal complementary sets compare cytochrome c oxidation
# as isoform supply changes. Each O2 still yields four drive units.
start: dict[Stock, Quantity] = {s: 0 * U for s in (cargo, bound, processed, leader, inserted, precursor, active)}
start.update(initial)
