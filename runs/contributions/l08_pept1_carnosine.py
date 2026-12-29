"""An optional dietary pulse delivers intact carnosine to CARNMT1.

Distinguish apical lumen from serum CNDP1 substrate. With fixed acid
supply, compare tripeptide digestion and anserine production. The sum
of all PEPT1 extents equals the increase in buffered proton units.

MAR06899. PMID 4825229 human jejunal Gly-Gly transport supports
a shared peptide carrier. Include one H+ omitted by GEM as for
neutral tripeptide in l11_pept1. With matched carnosine input,
compare anserine formation and glycine use by GART. Count two
glycine equivalents per intact dipeptide, one proton per entry.

MAR06900. Rat jejunum PMID 12068 supports intact Gly-Phe
uptake followed by cytosolic cleavage. Transfer this ordering
conditionally to human PEPT1. Assume the same effective mucosal
hydrolase sites accept Gly-Phe and Gly-Gly with equal affinity.
At equal Gly-Gly supply compare LAT2 exchange and glycine use.
One Gly-Phe releases one Phe and one Gly with buffered water.

MAR06913. Caco-2 transport competition favored Gly-Pro over
Pro-Gly (doi:10.1111/j.1476-5381.1994.tb17099.x). Keep sequence
order through entry. At fixed PAT1 supply compare PEPD cleavage
and proline use by EPRS1. Count one glycine and one proline per
import without assuming instant availability as free residues.
"""
from runs.contributions.l10_pepd import gly_pro
from runs.contributions.l05_spr import phe
from runs.contributions.l05_shmt1 import glycine
from runs.protein_turnover import degradation, synthesis
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, spend, move, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_carns1 import carnosine
from runs.contributions.l11_pept1 import active, acid, buffered, outside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DietaryCarnosine(Component):
    source = (
        "Human-GEM 2.2 MAR06871 one H+ per intact dipeptide. PMID 15630234 "
        "human Caco-2 uptake inhibited by competing peptides. Assume equal "
        "1 U occupancy scales for all cargos and 1/T turnover at unit acid. "
        "Tripeptide retains its existing low-load law, so immediate carrier "
        "competition here is one-sided. Both draw on finite luminal acid."
    )
    carrier: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    competitor: Stock = reads_amount(U)
    diglycine: Stock = reads_amount(U)
    aromatic_pair: Stock = reads_amount(U)
    proline_pair: Stock = reads_amount(U)
    carnosine_pool: Stock = reads_amount(U)
    diglycine_pool: Stock = reads_amount(U)
    gly_phe_pool: Stock = reads_amount(U)
    gly_pro_pool: Stock = reads_amount(U)
    proton: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    _rate = activity * carrier * proton / (half + cargo + competitor + diglycine + aromatic_pair + proline_pair)
    entry = cycle(
        rate=_rate * cargo,
        per_cycle=[move(1, cargo, carnosine_pool), move(1, proton, bound)], publish_extent=True,
    )
    diglycine_uptake = cycle(
        rate=_rate * diglycine,
        per_cycle=[move(1, diglycine, diglycine_pool), move(1, proton, bound)], publish_extent=True,
    )
    gly_phe_uptake = cycle(
        rate=_rate * aromatic_pair,
        per_cycle=[move(1, aromatic_pair, gly_phe_pool), move(1, proton, bound)], publish_extent=True,
    )
    gly_pro_uptake = cycle(
        rate=_rate * proline_pair,
        per_cycle=[move(1, proline_pair, gly_pro_pool), move(1, proton, bound)], publish_extent=True,
    )


class DiglycineHydrolase(Component):
    source = (
        "PMID 5435263, normal human mucosal Gly-Gly hydrolase activity. "
        "Assign an effective intracellular fraction without resolving "
        "isoform or brush-border activity. Borrow l10_cndp2 illustrative "
        "1 U half scale and 1/T turnover. Water buffered."
    )
    sites: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    aromatic: Stock = reads_amount(U)
    phenylalanine: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _rate = turnover * sites / (pair + aromatic + 1 * U)
    split_aromatic = cycle(
        rate=_rate * aromatic,
        per_cycle=[spend(1, aromatic), form(1, free), form(1, phenylalanine)],
        publish_extent=True,
    )
    cleave = cycle(
        rate=_rate * pair,
        per_cycle=[spend(1, pair), form(2, free)], publish_extent=True,
    )


sites = cell.stock(cytosol, "enterocyte_diglycine_hydrolase_sites", U)
pulse = cell.stock(cytosol, "luminal_diglycine", U)
pair = cell.stock(cytosol, "diglycine", U)
gly_phe_out = cell.stock(cytosol, "luminal_glycyl_l_phenylalanine", U)
gly_phe = cell.stock(cytosol, "glycyl_l_phenylalanine", U)
gly_pro_out = cell.stock(cytosol, "luminal_glycyl_l_proline", U)
diet = cell.stock(cytosol, "luminal_carnosine", U)
parts: tuple[Component, ...] = (
    DietaryCarnosine(
        carrier=active, cargo=diet, competitor=outside, carnosine_pool=carnosine,
        diglycine=pulse, diglycine_pool=pair, aromatic_pair=gly_phe_out, gly_phe_pool=gly_phe,
        proline_pair=gly_pro_out, gly_pro_pool=gly_pro, proton=acid, bound=buffered,
    ),
    DiglycineHydrolase(sites=sites, pair=pair, free=glycine, aromatic=gly_phe, phenylalanine=phe),
    synthesis(sites, 0 * U / T, source="Optional enterocyte activity pulse."),
    degradation(sites, 0.05 / T, source="Borrow illustrative CNDP2 20 T residence."),
    Access(pool=acid).named("pept1_proton_access"),
)
start: dict[Stock, Quantity] = {
    stock: 0 * U for stock in (diet, pulse, pair, sites, gly_phe_out, gly_phe, gly_pro_out)
}
