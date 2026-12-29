"""Hold a subset of exported polyadenylated messages outside initiation.

Q8WWM7 GO:0016071. Human cell co-immunoprecipitation and granule
colocalization (PMC3507954) motivate an ATXN2L-associated PABP pool.
Assume each exported PCIF1 reporter already carries one PABP unit.
A competent ATXN2L set reversibly retains one such message. Association
alone need not inhibit translation in vivo. Model only the retained
fraction as inaccessible to new starts. Use equal kinetics across Am
and m6Am, preserving the upstream uncertainty about cap effects.
Closed protein pulse, no message decay during this short comparison.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l04_pcif1 as caps, l05_cap as cap, translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PABPRetention(cap.CapPartner):
    source = "Q8WWM7. Borrow cap-partner exchange scales for the PABP-associated template."


class RetentionAccess(cap.CapAccess):
    source = "One common ATXN2L supply, using the illustrative 5/T cap allocation ceiling."


available = cell.stock(cytosol, "available_atxn2l_sets", U)


def cohort(name: str, message: Stock):
    retained = cell.stock(cytosol, name + "_atxn2l_pabp", U)
    engaged = cell.stock(cytosol, name + "_bound_ribosomes", U)
    product = cell.stock(cytosol, name + "_reporter_product", U)
    capture = PABPRetention(cap=message, partner=available, occupied=retained).named(name + "_retain")
    translation = tr.Translation(
        message=message, free=tr.free, engaged=engaged, product=product,
    ).named(name + "_translate")
    return (capture, translation), {retained: 0 * U, engaged: 0 * U, product: 0 * U}


plain, plain_start = cohort("cap_am", caps.plain)
marked, marked_start = cohort("cap_m6am", caps.marked)
parts: tuple[Component, ...] = (RetentionAccess(cap=available), *plain, *marked)
# Synthetic capacity equal to the FMR1-FXR1 example. Incoming RNA remains optional.
start: dict[Stock, Quantity] = {available: 0.5 * U, **plain_start, **marked_start}
