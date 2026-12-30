"""Return stored formyl folate to the cytosolic SHMT1 and GART cycle.

Compare MTHFS activity with matched 5-formyl-THF and serine pulses.
Follow formyl-GAR production and renewed THF use. Sum all three added
folates plus SHMT1 THF and methylene-THF. Each formyl-GAR retains one
glycine and one donated carbon. No complete purine production implied.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.bridge_supply import assemble_supply
from runs.contributions import l05_shmt1 as fol
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l01_ftcd import methenyl


class FolateMobilization(Component):
    source = (
        "P49914 GO:0030272, RHEA:10488. PMID 16365037, human cell and "
        "in vitro evidence for 5-formyl-THF mobilization in purine synthesis. "
        "Human MTHFD1 (NCBI Gene 4522) cyclohydrolase domain interconverts "
        "methenyl and 10-formyl forms. Assume buffered water and protons, "
        "equal effective forward and reverse constants, no channeling."
    )
    ligase: Stock = reads_amount(U)
    hydrolase: Stock = reads_amount(U)
    stored: Stock = reads_amount(U)
    methenyl: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    activation = parameter(1 / (U * U * T), nonnegative=True)
    exchange = parameter(1 / (U * T), nonnegative=True)
    cyclize = cycle(
        rate=activation * ligase * stored * atp,
        per_cycle=[move(1, stored, methenyl), move(1, atp, adp), form(1, phosphate)],
        publish_extent=True,
    )
    hydrolyze = flow(source=methenyl, target=donor, rate=exchange * hydrolase * methenyl)
    reverse = flow(source=donor, target=methenyl, rate=exchange * hydrolase * donor)


class GarFormylation(Component):
    source = (
        "Human GART EC 2.1.2.2. The transformylase domain uses the same "
        "trifunctional protein as GAR synthesis. Assume independent domains "
        "and negligible back reaction for a product-free pulse."
    )
    enzyme: Stock = reads_amount(U)
    gar: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    thf: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(
        rate=activity * enzyme * gar * donor,
        per_cycle=[move(1, gar, product), move(1, donor, thf)], publish_extent=True,
    )


mthfs = cell.stock(cytosol, "active_mthfs", U)
mthfd1 = cell.stock(cytosol, "active_mthfd1", U)
stored = cell.stock(cytosol, "five_formyl_thf", U)
donor = cell.stock(cytosol, "ten_formyl_thf", U)
fgar = cell.stock(cytosol, "formyl_gar", U)
mobilize = FolateMobilization(ligase=mthfs, hydrolase=mthfd1, stored=stored, methenyl=methenyl,
                              donor=donor, atp=atp_c, adp=adp_c, phosphate=phosphate_c)
formylate = GarFormylation(enzyme=fol.gart, gar=fol.gar, donor=donor, thf=fol.thf, product=fgar)
# Match the synthetic 1/T effective scales at unit amounts in l05_shmt1.
parts: tuple[Component, ...] = (mobilize, formylate, *(
    part for protein in (mthfs, mthfd1) for part in (
        synthesis(protein, 0.1 * U / T, source="Effective production at starting balance."),
        degradation(protein, 0.1 / T, source="Borrow illustrative SHMT1 retirement rate."),
    )
))
start: dict[Stock, Quantity] = {mthfs: 1 * U, mthfd1: 1 * U, stored: 0 * U, donor: 0 * U, fgar: 0 * U}


# Human MTHFD1, UniProtKB 2026_04 P11586. Release one free cytosolic chain per translation
# completion.
# UniProtKB P11586, RHEA:22812, reviewed subunit annotation, PMID 10828945.
# Count 2 mature chain equivalents per completed particle. The original mature start is
# preassembled. Steps, rates and the relative yield are assumed.
mthfd1_assembly, expression_birth = assemble_supply(
    parts, "MTHFD1", mthfd1, cytosol, ((1, 1, 2),),
    route="rapid", existing_message=True, shared=False,
    association=1 / (U * T), dissociation=0.05 / T,
    occupancy=0 / U, loss=0.025 / T,
    source="MTHFD1 precursor loss is illustrative. UniProtKB P11586 supports the assembly.",
)
parts = expression_birth.parts
start.update(expression_birth.start)
