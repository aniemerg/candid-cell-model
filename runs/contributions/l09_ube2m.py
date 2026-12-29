"""Limit renewal of active KEAP1 ligase with a finite activated NEDD8 pool.

R03 P61081 row 326025 GO:0061654 (IEA). CPX-8107 has two CUL3 units.
Human CUL3–KEAP1 association (PMC479737) motivates the target assembly.
Requiring both cullins modified before productive engagement is an
illustrative threshold. The existing active cohort bypasses induction.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_keap1 import ligase
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class Charge(Component):
    source = (
        "P61081 EC 2.3.2.34. Count preactivated E1-bound NEDD8, so upstream "
        "ATP use predates the pulse. Assume 1 T charging at unit donor."
    )
    free: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    rate_constant = parameter(1 / (U * T), nonnegative=True)
    accept = cycle(rate=rate_constant * free * donor,
                   per_cycle=[spend(1, free), spend(1, donor), form(1, loaded)])


class Neddylation(Component):
    source = (
        "Assume RBX1-assisted transfer with one loaded E2 per CUL3. "
        "Use equal per-site rates with two opportunities on the first step. "
        "Assume 1 T per site at 1 U loaded E2. Omit deneddylation and "
        "keep nascent assemblies stable until they enter the active pool."
    )
    free: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    nascent: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    first = cycle(rate=2 * transfer * loaded * nascent,
                  per_cycle=[spend(1, loaded), spend(1, nascent), form(1, free), form(1, single)])
    second = cycle(rate=transfer * loaded * single,
                   per_cycle=[spend(1, loaded), spend(1, single), form(1, free), form(1, active)],
                   publish_extent=True)


free = cell.stock(cytosol, "free_ube2m", U)
loaded = cell.stock(cytosol, "nedd8_ube2m", U)
donor = cell.stock(cytosol, "e1_activated_nedd8", U)
nascent = cell.stock(cytosol, "unmodified_crl3_keap1", U)
single = cell.stock(cytosol, "singly_neddylated_crl3_keap1", U)
# Charging UBE2M moved to l10b_e1_ube2m, which gates it on the second
# NEDD8 in the E1 adenylation site (R-HSA-8951751, PMID 17220875), as
# l10b_e1_ube2f does for the other E2. The lumped one-step charge that
# used to sit here let a free E2 take NEDD8 from any occupied E1 site,
# which the structures rule out, and let the two E2s draw independently
# instead of competing for one intermediate. Those modules import the
# stocks declared here; nothing is imported back, so the one owner of
# this process now lives there. The Charge class above is kept because
# it states the stoichiometry both gated steps still follow.
activate = Neddylation(free=free, loaded=loaded, nascent=nascent, single=single, active=ligase)
parts: tuple[Component, ...] = (
    activate, Access(pool=free).named("ube2m_access"),
    Access(pool=loaded).named("charged_ube2m_access"),
    synthesis(nascent, 0.05 * U / T, source="Redirect original KEAP1 supply before activation."),
    synthesis(free, 0.1 * U / T, source="Assume replacement at 1 U free E2."),
    degradation(free, 0.1 / T, source="Assume 10 T free lifetime, loaded enzyme protected."),
)
# Synthetic donor covers 0.5 U of new assemblies. Donor + loaded + single
# + twice second.extent tracks the initial donor within one interval.
start: dict[Stock, Quantity] = {
    free: 1 * U, loaded: 0 * U, donor: 1 * U, nascent: 0 * U, single: 0 * U,
}
