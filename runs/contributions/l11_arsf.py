"""P54793 RHEA:17261, PMID 9192838. ARSF activity on artificial
4-methylumbelliferyl sulfate supports a tracer illustration only.
Assume both enzymes access a common dilute aryl ester. No endogenous
target assigned. Use the shared SUMF1 precursor stoichiometry as in
Reactome R-HSA-1663150. Borrow ARSI transit and cleavage scales,
assuming similar processing and permissive extracellular pH.

With fixed ARSI input compare its secretion and cleavage extents as
ARSF precursor increases. Each new phenol corresponds to one external
sulfate. Each activated precursor costs two GSH and one oxygen.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions import l11_copii as coat
from runs.contributions.l02_erp18 import gsh, gssg
from runs.contributions.l02_selenbp1 import sulfur
from runs.contributions.l08_sulf1 import sulfate
from runs.contributions.l10_maoa import oxygen
from runs.contributions.l11_arsi import SecretedArylsulfatase, ester, phenol
from runs.contributions.l11_sumf1 import SulfataseActivation, enzyme
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EsterAccess(Component):
    source = "Assume proportional access above one ester pool/T, matching ARSI alone at unit enzyme."
    substrate: Stock = reads_amount(U)
    limit = parameter(1 / T, nonnegative=True)
    access = share(substrate, capacity=limit * substrate, grant=proportional)


precursor, er, loaded, outbound, golgi, active = (
    cell.stock(cytosol, name, U) for name in
    ("er_unmodified_arsf", "er_mature_arsf", "copii_arsf", "outbound_arsf",
     "golgi_arsf", "external_active_arsf")
)
parts: tuple[Component, ...] = (
    EsterAccess(substrate=ester),
    SulfataseActivation(enzyme=enzyme, precursor=precursor, mature=er, reduced=gsh,
                        oxidized=gssg, oxygen=oxygen, sulfide=sulfur).named("arsf_activation"),
    coat.Budding(cargo=er, capacity=coat.free, loaded=loaded, outbound=outbound,
                 arrived=golgi).named("arsf_export"),
    SecretedArylsulfatase(golgi=golgi, active=active, ester=ester, phenol=phenol,
                          released=sulfate).named("arsf_hydrolysis"),
    synthesis(precursor, 0 * U / T, source="Optional nascent ARSF cohort."),
    degradation(active, 0.1 / T, source="Borrow ARSI 10 T clearance time."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (precursor, er, loaded, outbound, golgi, active)}
