"""Compare export at 0.5/T and zero with AP2 and diferric transferrin.
Follow CDH1 maturation, TFRC reuse and later iron delivery. Include one
AP2 and one PCSK7 per coated state, one apo ligand in each cleaved
lumenal complex. Follow shed and membrane TFRC portions separately.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l01_tfr2 import returning1, apo
from runs.contributions.l06_cdh1_cleavage import pcsk7
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_gapvd1 import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class ConvertaseTransit(Component):
    source = (
        "Q16549 PMC7029121 AP2-dependent trafficking of PC7 and human "
        "TFRC shedding in endosomes. Select the Golgi-derived fraction. "
        "Optional export disabled for the original resident-only case. "
        "Borrow 0.5/T surface delivery scale and 1 T TFRC transit. "
        "Assume one AP2 per enzyme carrier, rapid uncoating, endosomal "
        "activity on apo-bearing TFRC after iron delivery, same unit "
        "cleavage as CDH1. Pool return and neutral-pH apo dissociation. "
        "Water and pH buffered. l06_cdh1_cleavage owns Golgi supply."
    )
    golgi: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    ap2: Stock = reads_amount(U)
    coated: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    remnant: Stock = reads_amount(U)
    soluble: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    export = parameter(0 / T, nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    deliver = flow(source=golgi, target=surface, rate=export * golgi)
    bind = cycle(rate=binding * ap2 * surface, per_cycle=[move(1, surface, coated), spend(1, ap2)])
    enter = cycle(rate=transit * coated, per_cycle=[move(1, coated, enzyme), form(1, ap2)])
    shed = cycle(rate=cleavage * enzyme * cargo,
                 per_cycle=[move(1, cargo, lumen), form(1, remnant)], publish_extent=True)
    exit = cycle(rate=transit * lumen, per_cycle=[move(1, lumen, soluble), form(1, ligand)])


surface, coated, enzyme, lumen, remnant, soluble = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "surface_pcsk7", "ap2_pcsk7", "endosomal_pcsk7", "endosomal_apo_soluble_tfrc",
        "endosomal_tfrc_stub", "outside_soluble_tfrc",
    )
)
route = ConvertaseTransit(golgi=pcsk7, surface=surface, ap2=free, coated=coated, enzyme=enzyme,
                          cargo=returning1, lumen=lumen, remnant=remnant, soluble=soluble, ligand=apo)
parts: tuple[Component, ...] = (
    route, Access(pool=pcsk7).named("golgi_pcsk7_access"),
    Access(pool=surface).named("surface_pcsk7_access"),
    *(degradation(s, 0.05 / T, source="Borrow Golgi PCSK7 20 T lifetime outside coated transit.")
      for s in (surface, enzyme)),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
