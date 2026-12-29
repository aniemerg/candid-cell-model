"""PMID 32167558 human SP6 binding to AMBN promoter DNA in vitro.
Assume positive control only in secretory ameloblasts. SP6 remains
nuclear. Transfer porcine recombinant AMBN processing by MMP20
(doi:10.1177/154405910708600209) to a single effective first cut,
leaving later trimming and incorporation into enamel unresolved.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_acan_mmp13 import AggrecanCollagenase
from runs.contributions.l09_mmp20 import active
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class AmeloblastOutput(Component):
    source = (
        "Assume 1 U SP6 half response and 1 U/T maximal AMBN output "
        "including transcription, translation and buffered precursor "
        "supply. Use a 1 T secretion delay for export-ready AMBN."
    )
    regulator: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    matrix_pool: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    capacity = parameter(1 * U / T, nonnegative=True)
    export = parameter(1 / T, nonnegative=True)
    produce = cycle(rate=capacity * regulator / (half + regulator), per_cycle=[form(1, cargo)])
    deliver = cycle(rate=export * cargo, per_cycle=[move(1, cargo, matrix_pool)])


class EnamelProcessing(AggrecanCollagenase):
    source = (
        "Borrow CDH1 encounter 1/(U T) and MMP13 residence 5 T. "
        "One active MMP20 returns per committed cut. Water buffered."
    )


sp6 = cell.stock(nucleus, "ameloblast_sp6", U)
cargo, secreted, occupied, amino, carboxyl = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "ambn_secretory", "ambn_extracellular", "mmp20_ambn", "ambn_n_product", "ambn_c_product",
    )
)
parts: tuple[Component, ...] = (
    AmeloblastOutput(regulator=sp6, cargo=cargo, matrix_pool=secreted),
    EnamelProcessing(enzyme=active, substrate=secreted, bound=occupied, residual=amino, released=carboxyl),
    Access(pool=active).named("mmp20_free_access"),
    synthesis(sp6, 0 * U / T, source="Conditional ameloblast input only."),
    degradation(sp6, 0.05 / T, source="Assume 20 T mean nuclear lifetime."),
)
# Compare CDH1 shedding at fixed MMP20. Occupied counts once toward
# enzyme and intact substrate. Each cut increases both ends equally.
start: dict[Stock, Quantity] = {s: 0 * U for s in (*states, sp6)}
