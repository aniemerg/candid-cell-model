"""UFM1 handling at the cytosolic face of the ER.

R03 Q9Y3C8 GO:0061657. Count loaded E1 and E2 separately. Use an
explicit added cohort of translocon-bound 60S, distinct from soluble
stalled ribosomes. Stop at modified RPL26 before deconjugation or reuse.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class UFMCharging(Component):
    source = (
        "PMID 24966333, purified UBA5 and UFC1. ATP binding favors "
        "transthiolation after activation. Assume a low-ATP linear limit "
        "for binding without charging a second ATP. Omit product inhibition. "
        "At unit stocks borrow UBA6 illustrative 1 T loading and 0.5 T transfer."
    )
    modifier: Stock = reads_amount(U)
    e1: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    e2: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    activation = parameter(1 / (U * U * T), nonnegative=True)
    transfer = parameter(2 / (U * U * T), nonnegative=True)
    load = cycle(
        rate=activation * modifier * e1 * atp,
        per_cycle=[spend(1, modifier), spend(1, e1), spend(1, atp),
                   form(1, loaded), form(1, amp), form(1, ppi)],
    )
    charge = cycle(
        rate=transfer * loaded * e2 * atp,
        per_cycle=[spend(1, loaded), spend(1, e2), form(1, charged), form(1, e1)],
        publish_extent=True,
    )


class RibosomeModification(Component):
    source = (
        "doi:10.1038/s41586-024-07093-w and doi:10.1038/s41586-024-07073-0 "
        "support a UFL1 complex acting on ER-associated 60S. Count a single "
        "UFM1 per RPL26, returning UFC1. Assume one T at unit ligase and cargo."
    )
    ligase: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    modify = cycle(
        rate=activity * ligase * target * charged,
        per_cycle=[spend(1, target), spend(1, charged), form(1, modified), form(1, free)],
        publish_extent=True,
    )


ufm1 = cell.stock(cytosol, "free_ufm1", U)
uba5 = cell.stock(cytosol, "active_uba5", U)
loaded = cell.stock(cytosol, "uba5_ufm1", U)
ufc1 = cell.stock(cytosol, "free_ufc1", U)
charged = cell.stock(cytosol, "ufc1_ufm1", U)
ligase = cell.stock(cytosol, "active_ufl1_complex", U)
target = cell.stock(cytosol, "er_translocon_60s", U)
modified = cell.stock(cytosol, "ufmylated_60s", U)
charging = UFMCharging(modifier=ufm1, e1=uba5, loaded=loaded, e2=ufc1,
                      charged=charged, atp=atp_c, amp=amp, ppi=ppi)
transfer = RibosomeModification(ligase=ligase, target=target, modified=modified,
                                charged=charged, free=ufc1)
enzymes = (uba5, ufc1, ligase)
parts: tuple[Component, ...] = (
    charging, transfer,
    *(synthesis(s, 0.1 * U / T, source="Assume replacement at 1 U idle protein.") for s in enzymes),
    *(degradation(s, 0.1 / T, source="Assume 10 T lifetime. Thioesters protected.") for s in enzymes),
    Access(pool=uba5).named("uba5_access"), Access(pool=ufc1).named("ufc1_access"),
    # Owner policies for pools that l06_ufsp1 also draws on: free UFM1
    # loss beside E1 loading, and the Lys122 lock beside ligase transfer.
    Access(pool=ufm1).named("free_ufm1_access"), Access(pool=charged).named("ufc1_ufm1_access"),
)
# Optional mature modifier pulse against unit enzyme and 60S supplies.
start: dict[Stock, Quantity] = {
    ufm1: 0 * U, uba5: 1 * U, loaded: 0 * U, ufc1: 1 * U, charged: 0 * U,
    ligase: 1 * U, target: 1 * U, modified: 0 * U,
}
