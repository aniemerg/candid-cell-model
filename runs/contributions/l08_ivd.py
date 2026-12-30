"""The matrix C5 branch draws on the ETF shared with C8 and C16 oxidation.

P26440 row 220352, GO:0016937. PMID 25450250 measured apparent Km of
1 µM isovaleryl-CoA and 2 µM ETF with recombinant human IVD and porcine
ETF. Apply to active FAD-loaded, persulfide-free sites with an assumed
local 1 µM/U scale for these two occupancy terms only. No conversion of
specific activity or assay duration to cell time.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.bridge_supply import assemble_supply
from runs.contributions.l05_dbt import product as isovaleryl
from runs.contributions.l10_etf import oxidized, radical
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class IsovalerylOxidation(Component):
    source = (
        "PMID 25450250. Approximate independent saturations and borrow "
        "l10_etf sequential reduction of two ETF to semiquinone per acyl "
        "chain. Hold FAD bound and protons buffered. Set turnover to yield "
        "0.4 U/T at 1 U each substrate and enzyme with 2 U oxidized ETF, "
        "matching the MCAD request under those amounts."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    turnover = parameter(1.6 / T, nonnegative=True)
    km_acyl = parameter(1 * U)
    km_etf = parameter(2 * U)
    oxidize = cycle(
        rate=turnover * enzyme * substrate / (km_acyl + substrate)
        * acceptor / (km_etf + acceptor),
        per_cycle=[move(1, substrate, product), move(2, acceptor, reduced)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_ivd", U)
methylcrotonyl = cell.stock(matrix, "3_methylcrotonyl_coa", U)
reaction = IsovalerylOxidation(enzyme=active, substrate=isovaleryl, product=methylcrotonyl,
                               acceptor=oxidized, reduced=radical)
# Measured: non-dividing primary human hepatocyte IVD half-lives 209.557
# and 229.617 h (Mathieson et al., PMID 29449567, row 2254, gene-level).
# Mean on a 10 min per T clock, replacing a borrowed 10 T lifetime.
rate = 0.693147 / (219.587 * 6 * T)
supply = synthesis(active, rate * (1 * U), source="Assume import and maturation balance at 1 U.")
loss = degradation(active, rate, source="Measured hepatocyte half-life, PMID 29449567 row 2254.")
parts: tuple[Component, ...] = (reaction, supply, loss)
# No new substrate. Include product in the DBT carbon and bound CoA balances.
start: dict[Stock, Quantity] = {active: 1 * U, methylcrotonyl: 0 * U}


# Human IVD, UniProtKB 2026_04 P26440. Use shared matrix delivery for a reviewed human
# transit-peptide annotation. TOM, TIM23-PAM and MPP passage are assumed.
# UniProtKB P26440, RHEA:12276, reviewed subunit annotation, PMID 9214289.
# Count 4 mature chain equivalents per completed particle. The original mature start is
# preassembled. Steps, rates and the relative yield are assumed.
ivd_assembly, expression_birth = assemble_supply(
    parts, "IVD", active, matrix, ((1, 1, 2), (2, 2, 4)),
    route="matrix", existing_message=True, shared=False,
    association=0.5 / (U * T), dissociation=0.025 / T,
    occupancy=0 / U, loss=0.01 / T,
    source="IVD precursor loss is illustrative. UniProtKB P26440 supports the assembly.",
)
parts = expression_birth.parts
start.update(expression_birth.start)
