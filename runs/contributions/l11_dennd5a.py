"""Compare PICK1 capture and GluA2 Golgi arrival after GDP-Rab39B
input with variable GTP. Include intermediate in GEF and Rab totals.
GDP is released before GTP binding, and only free GTP-Rab resets
through l12_rab39b. Count GDP and GTP on the appropriate Rab forms.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l12_rab39b import active, inactive
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RabThirtyNineExchange(Component):
    source = (
        "R-HSA-8877813 PMID 20937701 Rab39 exchange screen. Select "
        "DENND5A and extend family activity to neuronal RAB39B for "
        "PICK1-dependent traffic (PMID 25784538). Begin after GDI "
        "release and membrane targeting. Assume nucleotide-free "
        "intermediate protected until GTP capture. Borrow RAB1B unit "
        "exchange rates and share free GEF above two pools/T."
    )
    gef: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(gef, capacity=limit * gef, grant=proportional)
    release = parameter(1 / (U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    recruit = cycle(rate=release * gef * resting,
                    per_cycle=[move(1, resting, empty), spend(1, gef), form(1, gdp)])
    activate = cycle(rate=binding * empty * gtp,
                     per_cycle=[move(1, empty, active), spend(1, gtp), form(1, gef)], publish_extent=True)


gef = cell.stock(cytosol, "available_dennd5a", U)
empty = cell.stock(cytosol, "nucleotide_free_rab39b_dennd5a", U)
parts: tuple[Component, ...] = (
    RabThirtyNineExchange(gef=gef, resting=inactive, empty=empty, active=active, gdp=gdp, gtp=gtp),
    synthesis(gef, 0 * U / T, source="Optional neuronal exchange factor pulse."),
    degradation(gef, 0.1 / T, source="Borrow RIC1 10 T free lifetime."),
)
start: dict[Stock, Quantity] = {gef: 0 * U, empty: 0 * U}
