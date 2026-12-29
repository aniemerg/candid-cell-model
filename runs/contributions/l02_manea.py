"""R-HSA-964759. IUBMB EC 3.2.1.130, human MANEA Q5SRI9.
Select export-competent Glc1Man9GlcNAc2 after the ER lectin pass.
Assume a small fraction is already eligible for COPII at the
released stage. Do not assign this bypass to all ERQC clients.
Capture competes with luminal glucosidase II and coat recycling.

MANEA releases a disaccharide in the Golgi. Its glucose never enters
the ER ADPGK pool. Track Man8 lacking the glucose-bearing mannose
separately from the MAN1B1 M8B retrieval intermediate. One glucose
and nine mannoses remain across the two products. Water buffered.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l02_erqc_return import after
from runs.contributions.l03_dystroglycan import golgi_stock
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Endomannosidase(Component):
    source = (
        "Assume 1/(U T) activity like MAN1B1. Allow 2/T shared "
        "ER client use and 10% of generic COPII capture to represent "
        "a restricted accessible fraction. Neither is a measured yield."
    )
    source_pool: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    shorter: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(source_pool, capacity=limit * source_pool, grant=proportional)
    activity = parameter(1 / (U * T), nonnegative=True)
    cut = cycle(rate=activity * enzyme * substrate,
                per_cycle=[move(1, substrate, shorter), form(1, sugar)], publish_extent=True)


active = golgi_stock("active_manea")
substrate = golgi_stock("protein_glc1_man9")
m8a = golgi_stock("protein_manea_man8a")
sugar = golgi_stock("glucosylmannose")
loaded = cell.stock(cytosol, "copii_glc1_man9_bypass", U)
outbound = cell.stock(cytosol, "outbound_glc1_man9_bypass", U)
parts: tuple[Component, ...] = (
    Budding(cargo=after, capacity=free, loaded=loaded, outbound=outbound,
            arrived=substrate, capture=0.09 / (U * T)).named("glc1_man9_bypass"),
    Endomannosidase(source_pool=after, enzyme=active, substrate=substrate, shorter=m8a, sugar=sugar),
    synthesis(active, 0.05 * U / T, source="Assume delivery supporting 1 U active MANEA."),
    degradation(active, 0.05 / T, source="Borrow 20 T Golgi enzyme lifetime."),
)
start: dict[Stock, Quantity] = {
    active: 1 * U, substrate: 0 * U, m8a: 0 * U, sugar: 0 * U, loaded: 0 * U, outbound: 0 * U,
}
