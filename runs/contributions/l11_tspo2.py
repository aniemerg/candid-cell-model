"""Optional erythroid-context tracer, separate from endogenous ALA synthesis.

Supply an outside 5-aminolevulinate pulse and TSPO2 message. Ribosomes
committed to this route cannot serve the existing messages simultaneously.
Outside + cytosolic ALA + twice porphobilinogen counts the same ALA units.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class AlaImport(Component):
    source = (
        "Q5TGU0 rows 475838 and 475847 (IMP), PMID 31989647 human UT-7 "
        "and K562 cells. Borrow net uptake direction from ALA-dependent "
        "porphyrin accumulation. Direct translocation, co-substrate identity "
        "and coupling stoichiometry remain unresolved. Assume effective "
        "low-occupancy inward clearance over a finite tracer pulse. At "
        "one U surface protein the synthetic mean uptake time is one T."
    )
    surface: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    clearance = parameter(1 / (U * T), nonnegative=True)
    uptake = flow(source=outside, target=inside, rate=clearance * surface * outside,
                  publish_total=True)


class AlaCondensation(Component):
    source = (
        "P13716 rows 171834 (IDA), 171887 (ISS), RHEA:24064. Human "
        "UniProt P13716 Function and Cofactor: two ALA binding sites per "
        "subunit, zinc-dependent octamer. Count active subunit equivalents "
        "in assembled enzyme. Assume independent low-occupancy binding and "
        "buffer water, protons and zinc. At unit inputs choose one ALA U "
        "spent per T, comparable to reference uptake."
    )
    enzyme: Stock = reads_amount(U)
    ala: Stock = reads_amount(U)
    pbg: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    condense = cycle(
        rate=activity * enzyme * ala * ala,
        per_cycle=[spend(2, ala), form(1, pbg)], publish_extent=True,
    )


message = cell.stock(cytosol, "tspo2_mrna", U)
engaged = cell.stock(cytosol, "tspo2_ribosomes", U)
surface = cell.stock(cytosol, "active_surface_tspo2", U)
outside = cell.stock(cytosol, "extracellular_aminolevulinate_tracer", U)
ala = cell.stock(cytosol, "cytosolic_aminolevulinate_tracer", U)
alad = cell.stock(cytosol, "active_alad_subunits", U)
pbg = cell.stock(cytosol, "porphobilinogen_tracer", U)
# Assume immediate maturation and surface delivery after translation.
production = tr.Translation(
    message=message, free=tr.free, engaged=engaged, product=surface,
).named("translate_tspo2")
retirement = degradation(surface, 0.1 / T, source="Assume 10 T mean functional surface lifetime.")
supply = synthesis(alad, 0.1 * U / T, source="Assume net assembly balances retirement at 1 U.")
loss = degradation(alad, 0.1 / T, source="Synthetic 10 T enzyme lifetime exceeds pulse duration.")
entry = AlaImport(surface=surface, outside=outside, inside=ala)
conversion = AlaCondensation(enzyme=alad, ala=ala, pbg=pbg)
parts: tuple[Component, ...] = (production, retirement, supply, loss, entry, conversion)
start: dict[Stock, Quantity] = {
    message: 0 * U, engaged: 0 * U, surface: 0 * U, outside: 0 * U,
    ala: 0 * U, alad: 1 * U, pbg: 0 * U,
}
