"""R-HSA-9023626 distinguishes soluble DPP4(39-766) from the
surface enzyme in l05_gip. PMID 25217834 supports metalloprotease
shedding in human adipocytes and vascular smooth muscle. Assume
one active site transferred per shed chain, maintained dimerization
and a well-mixed local extracellular space. Track the remaining stub
separately. Do not infer a specific sheddase cleavage position.

At matched total enzyme vary shedding and follow GIPR recruitment.
Assume soluble and surface rates equal before dispersal. Count
each retained ectodomain on one side of the transfer and each free
GIP cleavage as one truncated peptide plus one dipeptide. No second
source of active enzyme. PYY remains a local surface client.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l05_gip as gip
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class SolubleGipProcessing(Component):
    source = "Optional effective shedding at 0.1/T to match surface loss. Water buffered."
    surface: Stock = reads_amount(U)
    stub: Stock = reads_amount(U)
    soluble: Stock = reads_amount(U)
    hormone: Stock = reads_amount(U)
    short: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    shedding = parameter(0 / T, nonnegative=True)
    release = cycle(rate=shedding * surface, per_cycle=[move(1, surface, soluble), form(1, stub)])
    cleave = cycle(rate=gip.reaction.activity * soluble * hormone,
                   per_cycle=[move(1, hormone, short), form(1, fragment)], publish_extent=True)


stub = cell.stock(cytosol, "dpp4_membrane_remnant", U)
soluble = cell.stock(cytosol, "external_soluble_dpp4", U)
route = SolubleGipProcessing(surface=gip.enzyme, stub=stub, soluble=soluble,
                             hormone=gip.ligand, short=gip.short, fragment=gip.fragment)
parts: tuple[Component, ...] = (
    route, Access(pool=gip.enzyme).named("dpp4_surface_access"),
    degradation(soluble, 0.5 / T, source="Assume local soluble enzyme disperses over 2 T."),
    degradation(stub, 0.1 / T, source="Borrow surface DPP4 lifetime for the remnant."),
)
start: dict[Stock, Quantity] = {stub: 0 * U, soluble: 0 * U}
