"""Cytosolic profilin II partitions between monomer and membrane.

P35080. PMID 7758455 compares human profilins and reports roughly
fivefold stronger monomer affinity for profilin I than II. Transfer
only the ratio, borrowing the XPO6 scenario PFN1 kinetic scale
and assuming the difference lies in encounter rates. Approximate
PIP2 association by one mutually exclusive lipid opportunity.

At matched PFN2 vary accessible PIP2 and compare ACTB available for
DIAPH1 and lipid available for PLC. Sum free and both occupied forms
for profilin II. Only the actin complex holds an ACTB monomer and
only the membrane complex holds PIP2. Follow initial partition before
nucleotide exchange or formin handoff.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l05_bdkrb2 import pip2
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import actb_protein, cytosol
from runs.nuclear_inventory import cell


class ProfilinPartition(TransContact):
    source = (
        "Assume 2 T residence for both partners. Use 0.2/(U T) "
        "monomer capture versus the PFN1 reference of 1/(U T). "
        "Borrow 1/(U T) lipid capture from cortical ezrin."
    )


class ProfilinTwoCapture(Component):
    source = __doc__
    receptor: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    association = parameter(0.2 / (U * T), nonnegative=True)
    dissociation = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=association * receptor * sites,
                 per_cycle=[move(1, receptor, occupied), spend(1, sites)])
    release = cycle(rate=dissociation * occupied,
                    per_cycle=[move(1, occupied, receptor), form(1, sites)])


free, bound, membrane = (cell.stock(cytosol, label, U) for label in (
    "cytosolic_pfn2", "pfn2_actb_monomer", "pfn2_pip2",
))
parts: tuple[Component, ...] = (
    Access(pool=free).named("pfn2_access"),
    ProfilinTwoCapture(receptor=free, sites=actb_protein, occupied=bound).named("pfn2_monomer"),
    ProfilinPartition(receptor=free, sites=pip2, occupied=membrane).named("pfn2_membrane"),
)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U, membrane: 0 * U}
