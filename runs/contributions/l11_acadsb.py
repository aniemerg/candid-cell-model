"""Branched C5 oxidation shares matrix ETF and ECHS1 with other acyl chains.

Count the CoA-bearing pulse across precursor, tiglyl and hydrated product.
Each oxidation generates two ETF semiquinones in the existing convention.
"""

from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l10_etf import oxidized, radical
from runs.contributions.l10_hsd17b10 import echs1
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BranchedOxidation(Component):
    source = (
        "P45954 rows 272630,272632 EXP. MedlinePlus Genetics ACADSB, "
        "isoleucine branch 2-methylbutyryl-CoA to tiglyl-CoA. Assume "
        "FAD retained and fast sequential electron transfers as in l10_etf. "
        "Match MCAD demand 0.4 U/T at 1 U enzyme, 1 U acyl and 2 U ETF. "
        "Assume ECHS1 hydration in the dilute regime as in l10_hsd17b10, "
        "UniProt P30084. Borrow its rate scale without assigning exclusive "
        "responsibility for branched-chain hydration. Water buffered."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    tiglyl: Stock = reads_amount(U)
    hydratase: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    oxidation = parameter(0.2 / (U * U * T), nonnegative=True)
    hydration = parameter(1 / (U * T), nonnegative=True)
    # Conditional kinetic update. These terms supersede the dilute or
    # illustrative midpoint assumptions for the named substrates only.
    # ECHS1 P30084, human apparent Km 57.87 uM for tiglyl-CoA, PMID 26251176.
    # Assume 10 micromolar per U for tiglyl_coa. Retain the original low-substrate slope.
    apparent_echs1_tiglyl = parameter(5.787 * U, within=(1e-8, 100000))
    oxidize = cycle(
        rate=oxidation * enzyme * substrate * acceptor,
        per_cycle=[move(1, substrate, tiglyl), move(2, acceptor, reduced)], publish_extent=True,
    )
    hydrate = flow(
        source=tiglyl, target=product, rate=(hydration * hydratase * tiglyl)
                 * apparent_echs1_tiglyl / (apparent_echs1_tiglyl + tiglyl), publish_total=True,
    )


active = cell.stock(matrix, "active_acadsb", U)
precursor = cell.stock(matrix, "2_methylbutyryl_coa", U)
tiglyl = cell.stock(matrix, "tiglyl_coa", U)
product = cell.stock(matrix, "2_methyl_3_hydroxybutyryl_coa", U)
reaction = BranchedOxidation(
    enzyme=active, substrate=precursor, acceptor=oxidized, reduced=radical,
    tiglyl=tiglyl, hydratase=echs1, product=product,
).named("acadsb_branchedoxidation")
# Measured: non-dividing primary human hepatocyte ACADSB half-lives 336.48
# and 458.183 h (Mathieson et al., PMID 29449567, row 47, gene-level).
# Mean on a 10 min per T clock, replacing an assumed 20 T lifetime.
rate = 0.693147 / (397.3315 * 6 * T)
# ACADSB forms a 4-chain enzyme. Mature ACADSB counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
acadsb_assembly = homomer(
    "ACADSB", matrix, active, ((1, 1, 2), (2, 2, 4)),
    particles=False, association=1 / (U * T),
    dissociation=0.1 / T, occupancy=0 / U, loss=0.025 / T,
    source=("UniProtKB P45954 (ACADSB), RHEA:47196. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
supply = synthesis(acadsb_assembly.chain, rate * (1 * U), source="Effective FAD loading and matrix import at 1 U.")
loss = degradation(active, rate, source="Measured hepatocyte half-life, PMID 29449567 row 47.")
parts: tuple[Component, ...] = (
    reaction, supply, loss,
    # ACADSB here, glycine conjugation in l03_methylbutyrylglycine and the
    # ACAD8 limb of l03_acad8_methylbutyryl all draw on the C5 ester.
    Access(pool=precursor).named("l03b_methylbutyryl_coa_access"),
)
start: dict[Stock, Quantity] = {active: 1 * U, precursor: 0 * U, tiglyl: 0 * U, product: 0 * U}


# ACADSB delivery ends at free chains. Assembly controls catalytic competence.
expression_birth = expression_sources.replace_supply(
    parts, "ACADSB", acadsb_assembly.chain, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
parts = (*parts, *acadsb_assembly.parts)
start.update(acadsb_assembly.start)
