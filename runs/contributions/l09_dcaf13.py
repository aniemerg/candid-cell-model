"""Q9NV06. PMID 34516797 human SSU processome structures and
PMID 30111536 mouse evidence for CRL4-DCAF13 targeting SUV39H1.
Transfer only the substrate relationship to an optional human nuclear
cohort. Assume exchangeable DCAF13 before assembly and independent
partner sets lacking just DCAF13 as in the NOP58 supplement. Count
one DCAF13 per completed set through all processome states. Follow
47S use and STK38-dependent K9 methylation at fixed DDB1 supply.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l05_processome import available
from runs.contributions.l07_stk38 import suv39h1
from runs.contributions.l09_asb7 import tagged
from runs.contributions.l09_crbn import Assembly, cul4a, ddb1
from runs.contributions.l09_spop import Tagging, nuclear_donor
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class SsuCompletion(Component):
    source = (
        "Assume one encounter per precursor at 1/(U T) to match "
        "CRL4 assembly at unit partners. Treat incorporation as "
        "stable over the pulse, without inferring native order."
    )
    factor: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    incorporate = cycle(rate=binding * factor * precursor,
                        per_cycle=[move(1, precursor, complete), spend(1, factor)],
                        publish_extent=True)


factor, precursor, ligase = (
    cell.stock(nucleus, name, U) for name in ("available_dcaf13", "ssu_sets_lacking_dcaf13", "crl4a_dcaf13")
)
# Choose CUL4A and borrow ASB7's single tagging package and delivery queue.
parts: tuple[Component, ...] = (
    SsuCompletion(factor=factor, precursor=precursor, complete=available).named("dcaf13_ssu"),
    Assembly(scaffold=cul4a, adaptor=ddb1, receptor=factor, active=ligase).named("assemble_crl4a_dcaf13"),
    Tagging(ligase=ligase, donor=nuclear_donor, client=suv39h1, tagged=tagged).named("dcaf13_suv39h1"),
    Access(pool=factor).named("dcaf13_access"),
    synthesis(factor, 0 * U / T, source="Conditional DCAF13 pulse."),
    degradation(ligase, 0.1 / T, source="Borrow CRBN assembled lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (factor, precursor, ligase)}
