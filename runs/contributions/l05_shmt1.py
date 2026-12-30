"""One-carbon exchange feeds the glycine incorporation step of purine synthesis.

R03 P34896 rows 243268-9 (IDA), RHEA:15481 and Human-GEM MAR03845.
Use the cytosolic reaction in both directions. The supplied folate cohort
is closed, and methylene-THF can support reverse flux. Glycine removal
can shift net transfer even with no change in the SHMT1 amount.
Water and protons are implicit. No mitochondrial folate exchange.

Supply a serine pulse through l06_asct1. Follow GAR production, the
competing ASCT1 exchange and ATP use. Each GAR counts one incorporated
glycine, without implying completion of an entire purine. Synthetic U
and T scales, no thermodynamic equilibrium constant inferred.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount,
    share, spend,
)
from runs.bridge_supply import assemble_supply
from runs.contributions.l06_asct1 import serine
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class OneCarbonTransfer(Component):
    source = (
        "Human-GEM MAR03845. Assume PLP-loaded SHMT1 and symmetric "
        "unsaturated encounter rates giving 1/T at unit enzyme and "
        "cosubstrate. Split access above a synthetic two turnovers per T."
    )
    enzyme: Stock = reads_amount(U)
    serine: Stock = reads_amount(U)
    thf: Stock = reads_amount(U)
    glycine: Stock = reads_amount(U)
    methylene: Stock = reads_amount(U)
    forward = parameter(1 / (U * U * T), nonnegative=True)
    reverse = parameter(1 / (U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    ser_access = share(serine, capacity=ceiling * serine, grant=proportional)
    gly_access = share(glycine, capacity=ceiling * glycine, grant=proportional)
    donate = cycle(
        rate=forward * enzyme * serine * thf,
        per_cycle=[spend(1, serine), spend(1, thf), form(1, glycine), form(1, methylene)],
        publish_extent=True,
    )
    accept = cycle(
        rate=reverse * enzyme * glycine * methylene,
        per_cycle=[spend(1, glycine), spend(1, methylene), form(1, serine), form(1, thf)],
        publish_extent=True,
    )


class GarSynthesis(Component):
    source = (
        "Human-GEM MAR04799, human GART synthetase domain. Pool activated "
        "glycine transfer into a single ATP-coupled event. Assume a short "
        "pulse of accessible phosphoribosylamine and 1/T use at unit inputs."
    )
    enzyme: Stock = reads_amount(U)
    glycine: Stock = reads_amount(U)
    amine: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    gar: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * U * T), nonnegative=True)
    incorporate = cycle(
        rate=activity * enzyme * amine * glycine * atp,
        per_cycle=[spend(1, amine), spend(1, glycine), spend(1, atp),
                   form(1, gar), form(1, adp), form(1, phosphate)],
        publish_extent=True,
    )


shmt1 = cell.stock(cytosol, "active_shmt1", U)
gart = cell.stock(cytosol, "active_gart", U)
thf = cell.stock(cytosol, "tetrahydrofolate", U)
methylene = cell.stock(cytosol, "methylene_thf", U)
glycine = cell.stock(cytosol, "glycine", U)
amine = cell.stock(cytosol, "phosphoribosylamine", U)
gar = cell.stock(cytosol, "glycinamide_ribonucleotide", U)
exchange = OneCarbonTransfer(
    enzyme=shmt1, serine=serine, thf=thf, glycine=glycine, methylene=methylene,
)
ligation = GarSynthesis(
    enzyme=gart, glycine=glycine, amine=amine, atp=atp_c, adp=adp_c, phosphate=phosphate_c, gar=gar,
)
parts: tuple[Component, ...] = (exchange, ligation, *(
    process for enzyme in (shmt1, gart) for process in (
        synthesis(enzyme, 0.1 * U / T, source="Assume balanced supply of active enzyme."),
        degradation(enzyme, 0.1 / T, source="Synthetic 10 T lifetime, slow compared to transfer."),
    )
))
# Follow newly exchanged glycine and GAR. Begin with unloaded THF.
start: dict[Stock, Quantity] = {
    shmt1: 1 * U, gart: 1 * U, thf: 1 * U, methylene: 0 * U,
    glycine: 0 * U, amine: 0.25 * U, gar: 0 * U,
}


# Human GART, UniProtKB 2026_04 P22102. Release one free cytosolic chain per translation
# completion.
# UniProtKB P22102, RHEA:17453, reviewed subunit annotation, PMID 20631005.
# Count 2 mature chain equivalents per completed particle. The original mature start is
# preassembled. Steps, rates and the relative yield are assumed.
# Free assembled equivalents can still enter the shared purinosome.
# Retain the existing allocation for the mature pool.
gart_assembly, expression_birth_gart = assemble_supply(
    parts, "GART", gart, cytosol, ((1, 1, 2),),
    route="rapid", existing_message=True, shared=True,
    association=1 / (U * T), dissociation=0.01 / T,
    occupancy=0 / U, loss=0.05 / T,
    source="GART precursor loss is illustrative. UniProtKB P22102 supports the assembly.",
)
parts = expression_birth_gart.parts
start.update(expression_birth_gart.start)


# Human SHMT1, UniProtKB 2026_04 P34896. Release one free cytosolic chain per translation
# completion.
# UniProtKB P34896, RHEA:15481, reviewed subunit annotation, PMID 24698160, PMID 25619277,
# PMID 30035852, PMID 38996576.
# The reported organization contains 2 groups of 2 chains.
# Count 4 mature chain equivalents per completed particle. The original mature start is
# preassembled. Steps, rates and the relative yield are assumed.
shmt1_assembly, expression_birth = assemble_supply(
    parts, "SHMT1", shmt1, cytosol, ((1, 1, 2), (2, 2, 4)),
    route="rapid", existing_message=True, shared=False,
    association=1 / (U * T), dissociation=0.025 / T,
    occupancy=1 / U, loss=0.05 / T,
    source="SHMT1 precursor loss is illustrative. UniProtKB P34896 supports the assembly.",
)
parts = expression_birth.parts
start.update(expression_birth.start)
