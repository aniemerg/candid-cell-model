"""An optional GPR158 assembly cohort draws CCT away from ACTB.

Reactome R-HSA-8850529 and R-HSA-8850534, PMID 19376773. Follow
RGS7 specifically. Human CCT structures (PMC10841713) support the
PhLP1-assisted folding intermediate. Choose the Reactome handoff
order with PDCL gone before RGS7 binds. Time of CCT release relative
to partner capture is uncertain. Use a cytosolic pool in rapid access
to the inner membrane face and count one available receptor docking
site per RGS7:GNB5. Product enters l06_gpr158 including its loss.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_folding import cct
from runs.contributions.l06_gpr158 import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BetaFiveAssembly(Component):
    source = (
        "Borrow OtherClients capture scale and 2 T mean folding time. "
        "Assume rapid co-loading and 1/T subsequent steps at unit partners. "
        "Hold finite cohorts stable during assembly, pooling chamber nucleotide "
        "cycling into the folding delay as for ACTB. One CCT unit per client."
    )
    cage: Stock = reads_amount(U)
    helper: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    loading: Stock = reads_amount(U)
    folded: Stock = reads_amount(U)
    regulator: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    folding = parameter(0.5 / T, nonnegative=True)
    association = parameter(1 / (U * T), nonnegative=True)
    exit_rate = parameter(1 / T, nonnegative=True)
    docking = parameter(1 / (U * T), nonnegative=True)
    load = cycle(rate=capture * cage * helper * beta,
                 per_cycle=[move(1, beta, loading), spend(1, cage), spend(1, helper)])
    fold = cycle(rate=folding * loading,
                 per_cycle=[move(1, loading, folded), form(1, helper)])
    bind = cycle(rate=association * folded * regulator,
                 per_cycle=[move(1, folded, paired), spend(1, regulator)])
    release = cycle(rate=exit_rate * paired,
                    per_cycle=[move(1, paired, dimer), form(1, cage)])
    recruit = cycle(rate=docking * site * dimer,
                    per_cycle=[move(1, dimer, ready), spend(1, site)], publish_extent=True)


pdcl = cell.stock(cytosol, "free_pdcl", U)
beta = cell.stock(cytosol, "nascent_gnb5", U)
loading = cell.stock(cytosol, "pdcl_gnb5_cct", U)
folded = cell.stock(cytosol, "folded_gnb5_cct", U)
rgs7 = cell.stock(cytosol, "free_rgs7", U)
paired = cell.stock(cytosol, "rgs7_gnb5_cct", U)
dimer = cell.stock(cytosol, "rgs7_gnb5", U)
site = cell.stock(cytosol, "surface_gpr158_available", U)
assembly = BetaFiveAssembly(cage=cct, helper=pdcl, beta=beta, loading=loading,
                            folded=folded, regulator=rgs7, paired=paired,
                            dimer=dimer, site=site, ready=free)
parts: tuple[Component, ...] = (
    assembly,
    synthesis(pdcl, 0.05 * U / T, source="Assume unit steady abundance without clients."),
    degradation(pdcl, 0.05 / T, source="Assume only free PDCL retires over 20 T like GPR158."),
)
# Supply 0.4 U each of beta and site in place of a preassembled pulse.
# Compare GNAO1 reset and ACTB delivery at matching vs scarce RGS7.
# Count loading + folded + paired with all other occupied and free CCT.
# Keep this cohort separate from anonymous OtherClients.
start: dict[Stock, Quantity] = {
    pdcl: 1 * U, beta: 0 * U, loading: 0 * U, folded: 0 * U,
    rgs7: 0 * U, paired: 0 * U, dimer: 0 * U, site: 0 * U,
}
