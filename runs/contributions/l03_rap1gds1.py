"""P52306. PMID 21242305 supports catalytic GDP exchange and
preference for nucleotide-free RhoA. PMC6156624 human SmgGDS-558
complex with farnesylated RhoA motivates a prenyl-shielded state.
Extrapolate to geranylgeranylated RhoA at a cytosol-facing membrane.
Select the short isoform only and leave RAC1 unchanged.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_arhgap18 import membrane, signal, gdp, gtp
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class SmgExchange(Component):
    source = (
        "Assume equal GTP and GDP return slopes, borrowing "
        "one T exchange at unit partners from l02_arhgap18. "
        "Assume immediate membrane return on nucleotide capture. "
        "Ignore binding to occupied RhoA outside GDP release."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    diphosphate: Stock = reads_amount(U)
    triphosphate: Stock = reads_amount(U)
    opening = parameter(1 / (U * T), nonnegative=True)
    closing = parameter(1 / (U * T), nonnegative=True)
    release = cycle(rate=opening * enzyme * substrate,
                    per_cycle=[move(1, substrate, empty), spend(1, enzyme), form(1, diphosphate)])
    reset = cycle(rate=closing * empty * diphosphate,
                  per_cycle=[move(1, empty, substrate), form(1, enzyme), spend(1, diphosphate)])
    activate = cycle(rate=closing * empty * triphosphate,
                     per_cycle=[move(1, empty, product), form(1, enzyme), spend(1, triphosphate)],
                     publish_extent=True)


active = cell.stock(cytosol, "free_smggds_558", U)
bound = cell.stock(cytosol, "smggds_558_empty_prenyl_rhoa", U)
parts: tuple[Component, ...] = (
    SmgExchange(enzyme=active, substrate=membrane, empty=bound, product=signal,
                diphosphate=gdp, triphosphate=gtp),
    Access(pool=bound).named("smggds_nucleotide_access"),
    Access(pool=active).named("smggds_free_access"),
    degradation(active, 0.1 / T, source="Closed pulse with 10 T free lifetime borrowed from ARHGAP18."),
)
# At fixed total guanine nucleotides compare DIAPH1 growth as GDP
# rises. Count one RhoA and prenyl in bound but no nucleotide.
start: dict[Stock, Quantity] = {active: 0 * U, bound: 0 * U}
