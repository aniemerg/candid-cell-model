"""Q9UBK7 RHEA:19669. PMC5556974 supports similar ciliation
function of human RABL2A and B and intrinsic nucleotide exchange.
Adopt the RABL2B capture and IFT handoff mechanism for A, including
IFT-dependent hydrolysis (PMID 37606072). Keep paralog identity
through hydrolysis. Assume rapid return of GDP-bound protein.

Compare RABL2B entry and IFT tubulin delivery with and without
RABL2A supply at fixed CEP19. Each occupied CEP19 holds one GTPase.
Each A entry holds one GTP, one RABL2A, one IFT pair and one tubulin
dimer. Hydrolysis returns phosphate and GDP-bound A. Count guanine
across free and protein-bound nucleotides. Only apo protein retires.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l12_rabl2b import BasalTransfer, basal, cilium, empty, loaded, phosphate_c, soluble
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RablTwoExchange(Component):
    source = (
        "Assume dilute capture of GTP and rapid GDP release on 1 T "
        "scales at unit inputs. Resolve a GTP-rich interval, omitting "
        "GDP rebinding. Permit 2/T access to apo protein and free CEP19."
    )
    apo: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    triphosphate: Stock = reads_amount(U)
    diphosphate: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    load = cycle(rate=binding * apo * triphosphate,
                 per_cycle=[move(1, apo, active), spend(1, triphosphate)], publish_extent=True)
    unload = cycle(rate=release * inactive,
                   per_cycle=[move(1, inactive, apo), form(1, diphosphate)], publish_extent=True)


apo, active, docked, inactive = (
    cell.stock(cytosol, name, U) for name in (
        "rabl2a_apo", "rabl2a_gtp", "cep19_rabl2a_gtp", "rabl2a_gdp",
    )
)
entering = cell.stock(cilium, "rabl2a_gtp_ift74_81_tubulin", U)
route = BasalTransfer(basal=basal, active=active, docked=docked, sites=empty, cargo=soluble,
                      entering=entering, released=loaded, inactive=inactive, pi=phosphate_c).named("rabl2a_entry")
parts: tuple[Component, ...] = (
    route, RablTwoExchange(apo=apo, active=active, inactive=inactive, triphosphate=gtp, diphosphate=gdp),
    Access(pool=apo).named("rabl2a_apo_access"), Access(pool=basal).named("cep19_access"),
    synthesis(apo, 0 * U / T, source="Optional newly available RABL2A."),
    degradation(apo, 0.1 / T, source="Assume 10 loading times of free protein residence."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (apo, active, docked, inactive, entering)}
