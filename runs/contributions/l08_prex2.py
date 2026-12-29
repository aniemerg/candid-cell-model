"""Q70Z35. PMID 15304343, human P-Rex2 biochemical and cell assays
support Rac exchange responsive to G beta gamma and PIP3. Select
only the coincident increment, leaving single-input effects unresolved.
Treat membrane-accessible beta gamma as compatible and PIP3 binding
as rapid with negligible lipid depletion.

Compare Gi2 assembly and FMNL1 recruitment at equal lipid and
GTP supply with varied PREX2. Include one beta gamma and PREX2
per contact. RAC1 retains incoming GTP, releasing one GDP.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_eps8l1 import EpsAdaptor, SosRac, pip3, inactive, rac, gtp, gdp
from runs.contributions.l08_gnai2 import anchor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PrexRecruitment(EpsAdaptor):
    source = "Assume one PREX2 per dimer. Borrow EPS8L1 1/(U T) binding and 2 T dwell."


class PrexExchange(SosRac):
    source = (
        "Borrow SOS1-Rac 1/T turnover and 1 U half-response for "
        "PIP3, GTP and RAC1-GDP. Retain the beta gamma complex."
    )


free = cell.stock(cytosol, "available_prex2", U)
held = cell.stock(cytosol, "membrane_prex2_beta_gamma", U)
parts: tuple[Component, ...] = (
    PrexRecruitment(receptor=free, sites=anchor, occupied=held),
    PrexExchange(complexed=held, lipid=pip3, resting=inactive, activated=rac, donor=gtp, released=gdp),
    Access(pool=free).named("prex2_access"),
    synthesis(free, 0 * U / T, source="Optional PREX2 pulse."),
    degradation(free, 0.1 / T, source="Assume SOS1-like 10 T residence while free."),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
