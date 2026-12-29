"""SL1-equipped rDNA promoters feed a nuclear 47S precursor cohort.

R03 CPX-7978 ComplexTab 1229 Description (ECO:0005547, inferred) places
SL1 and UBTF1 at the core promoter recruiting Pol I. A slot represents
a pre-equipped promoter, with the (0) subunit counts unresolved. CPX-467
Description motivates rDNA sensitivity to chromatin state. Using the same
pooled open fraction as Pol II is illustrative, without locus resolution,
direct regulation by a particular mark, or an eNoSC mechanism.

Rates and amounts are synthetic. Track only new transcripts, with nucleotides
implicit. Count promoter clearance separately so another Pol I may load before
the previous transcript finishes. Processing is downstream of this module.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.nuclear_inventory import cell, nucleus


class SL1Recruitment(Component):
    source = "R03 CPX-7978 Description. One engaged polymerase per occupied promoter."
    ready: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    recruit = cycle(
        rate=loading * free * ac.recruitable.of(ready, opened, closed),
        per_cycle=[spend(1, free), spend(1, ready), form(1, occupied)],
        publish_extent=True,
    )


class PrecursorSynthesis(Component):
    source = (
        "R03 Q9H9Y6 GO:0006362 definition, GO:0042790 row 691539 (NAS) "
        "and CPX-7978 Description. Assume one 47S per completion and Pol I reuse."
    )
    occupied: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    elongating: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    clearance = parameter(1 / T, nonnegative=True)
    completion = parameter(0.5 / T, nonnegative=True)
    initiate = cycle(
        rate=clearance * occupied,
        per_cycle=[spend(1, occupied), form(1, ready), form(1, elongating)],
        publish_extent=True,
    )
    release = cycle(
        rate=completion * elongating,
        per_cycle=[spend(1, elongating), form(1, free), form(1, precursor)],
        publish_extent=True,
    )


sl1_ready = cell.stock(nucleus, "sl1_ready_promoters", U)
pol1_free = cell.stock(nucleus, "free_pol_i", U)
pic = cell.stock(nucleus, "sl1_pol_i_pic", U)
productive = cell.stock(nucleus, "productive_pol_i", U)
pre_rrna = cell.stock(nucleus, "pre_rrna_47s", U)
start: dict[Stock, Quantity] = {
    sl1_ready: 1 * U, pol1_free: 1 * U, pic: 0 * U, productive: 0 * U, pre_rrna: 0 * U,
}
sl1 = SL1Recruitment(
    ready=sl1_ready, free=pol1_free, occupied=pic, opened=ac.opened, closed=ac.closed,
)
synthesis = PrecursorSynthesis(
    occupied=pic, ready=sl1_ready, elongating=productive, free=pol1_free, precursor=pre_rrna,
)
parts: tuple[Component, ...] = (sl1, synthesis)
