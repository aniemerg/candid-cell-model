"""A pulse of untranslated RPL31 messages can expand later 60S supply.

Count first starts explicitly. An initiated message joins a reusable pool,
so its subsequent starts compete with untouched templates for tr.free.
No template decay during the comparison. Extra translation can initially
delay other starts even when assembly later increases capacity.

R03 P62899 rows 338751 and 338753 (IDA). Human pre-60S PDB 9XJA,
HEK293T in situ particle, entity 34, one eL31 chain. Borrow occupancy
only. Assume nuclear insertion and pool additional rRNA processing, 5S
supply and other large subunit proteins into one effective assembly step.
All U and T values are illustrative.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs import protein_turnover as pt
from runs.contributions import l05_processome as ssu, translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class FirstStart(Component):
    source = (
        "P62899 primary gene RPL31. Use the shared translation loading "
        "coefficient as a first-start estimate. Template status changes "
        "only when a ribosome is granted."
    )
    backlog: Stock = reads_amount(U)
    template: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    initiate = cycle(
        rate=loading * backlog * free,
        per_cycle=[spend(1, backlog), spend(1, free), form(1, template), form(1, engaged)],
        publish_extent=True,
    )


class LargeSubunitSupply(Component):
    source = (
        "P62899 GO:0022625 and PDB 9XJA. One eL31 and one 28S/5.8S "
        "coding set per new subunit. Assume import and final export delays "
        "comparable to the shared pre-40S transit time, with unassembled "
        "cytosolic loss competing for new protein."
    )
    protein: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    rrna: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    large: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    assembly = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(protein, capacity=ceiling * protein, grant=proportional)
    enter = flow(source=protein, target=imported, rate=transit * protein)
    assemble = cycle(
        rate=assembly * imported * rrna,
        per_cycle=[spend(1, imported), spend(1, rrna), form(1, precursor)],
        publish_extent=True,
    )
    export = flow(source=precursor, target=large, rate=transit * precursor, publish_total=True)


backlog = cell.stock(cytosol, "untranslated_rpl31_mrna", U)
template = cell.stock(cytosol, "initiated_rpl31_mrna", U)
engaged = cell.stock(cytosol, "rpl31_ribosomes", U)
protein = cell.stock(cytosol, "free_rpl31", U)
imported = cell.stock(nucleus, "free_rpl31", U)
precursor = cell.stock(nucleus, "rpl31_pre_60s", U)
first = FirstStart(backlog=backlog, template=template, free=tr.free, engaged=engaged)
translation = tr.Translation(
    message=template, free=tr.free, engaged=engaged, product=protein,
).named("translate_rpl31")
loss = pt.degradation(protein, 0.1 / T, source="Assume free loss tenfold slower than import.")
supply = LargeSubunitSupply(
    protein=protein, imported=imported, rrna=ssu.remainder, precursor=precursor, large=ssu.spare,
)
parts: tuple[Component, ...] = (first, translation, loss, supply)
# Track an explicitly supplied cohort only. Preexisting ribosomes are intact.
start: dict[Stock, Quantity] = {
    backlog: 0 * U, template: 0 * U, engaged: 0 * U, protein: 0 * U,
    imported: 0 * U, precursor: 0 * U,
}
