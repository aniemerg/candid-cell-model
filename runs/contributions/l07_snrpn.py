"""Conditional SmN allocation before delivery of mature U2 and U4 particles.

P63162 rows 851651 and 845709 infer U2 and U4 membership by ancestry.
Immunoprecipitation in SmN-expressing cell lines (PMC309999) supports
U2 and context-dependent incorporation. Human pre-B structures
(doi:10.1038/s41422-018-0094-7) establish a U4 Sm ring, not a specific
SmN fraction. Compare U4 capture off and on as an explicit uncertainty.

Move 0.5 U each from existing free U2 and U4 to their respective
cytosolic precursor sets. Supply 0.5 U SmN. Each set lacks one SmN
equivalent and has no SmB replacement in this comparison. Collapse Sm
assembly, import and maturation into one encounter. Assume SmN stays
with its particle through the existing recycling reactions. The sum
of assembly extents and residual SmN equals the initial SmN pulse.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l04_u2af import free_u2
from runs.contributions.l04_u46 import u4
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SmNIncorporation(Component):
    source = (
        "P63162. Equal unit-input delays of 1 T match the U2 loading scale "
        "for comparison only. Use a closed SmN cohort over the interval."
    )
    protein: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    assembly = parameter(1 / (U * T), nonnegative=True)
    deliver = cycle(
        rate=assembly * protein * precursor,
        per_cycle=[spend(1, protein), spend(1, precursor), form(1, mature)],
        publish_extent=True,
    )


snrpn = cell.stock(cytosol, "snrpn_free", U)
partial2 = cell.stock(cytosol, "u2_snrpn_receptive", U)
partial4 = cell.stock(cytosol, "u4_snrpn_receptive", U)
start: dict[Stock, Quantity] = {snrpn: 0 * U, partial2: 0 * U, partial4: 0 * U}
load2 = SmNIncorporation(protein=snrpn, precursor=partial2, mature=free_u2).named("snrpn_u2")
load4 = SmNIncorporation(protein=snrpn, precursor=partial4, mature=u4).named("snrpn_u4")
parts: tuple[Component, ...] = (load2, load4, RemodelerAccess(pool=snrpn).named("snrpn_access"))
