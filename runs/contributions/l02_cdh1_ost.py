"""A signal-cleaved CDH1 tracer competes for the shared OST-A pool.

R-HSA-9816276. PMID 18491227 links absence of the Asn633 glycan
to folding loss and ERAD in a human E-cadherin study. Track that
one site, with other glycans preinstalled. PMID 19167329 supports
cotranslational STT3A in mammals. Its assignment to this individual
site is an assumption. Leave the buffered l06_cdh1_spc cohort separate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_ost import Trimming, carrier, donor, edem
from runs.contributions.l06_mogs import glycosylated
from runs.contributions.l06_osta import active
from runs.contributions.l09_erad import presented
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CadherinWindow(Component):
    source = (
        "ER lumenal site on a membrane-bound nascent chain with translation "
        "capacity prepaid. Borrow l06_osta capture and transfer scales. "
        "Allow the site to become inaccessible before recruitment with "
        "1 T mean delay. Once engaged assume transfer before release. "
        "For this selected cohort a miss leads to persistent misfolding."
    )
    chain: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    missed: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    expiry = parameter(1 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(chain, capacity=limit * chain, grant=proportional)
    engage = cycle(rate=association * chain * enzyme,
                   per_cycle=[move(1, chain, occupied), spend(1, enzyme)])
    attach = cycle(rate=transfer * occupied * donor,
                   per_cycle=[move(1, occupied, modified), move(1, donor, carrier), form(1, enzyme)],
                   publish_extent=True)
    miss = cycle(rate=expiry * chain, per_cycle=[move(1, chain, missed)], publish_extent=True)


chain = cell.stock(cytosol, "er_cdh1_exposed_site", U)
occupied = cell.stock(cytosol, "er_cdh1_ost_a", U)
missed = cell.stock(cytosol, "er_cdh1_missed_site", U)
route = CadherinWindow(chain=chain, enzyme=active, occupied=occupied, donor=donor,
                       carrier=carrier, modified=glycosylated, missed=missed)
# Assume one remaining N-glycan is eligible for common EDEM presentation.
trim = Trimming(machinery=edem, client=missed, eligible=presented).named("cdh1_erad_trimming")
parts: tuple[Component, ...] = (route, trim)
# Replace a direct glycosylated pulse with this input. Compare MOGS delivery
# and missed chains with competing OST-A clients. Count occupied in OST-A
# and CDH1 totals. Each successful transfer returns one carrier.
start: dict[Stock, Quantity] = {chain: 0 * U, occupied: 0 * U, missed: 0 * U}
