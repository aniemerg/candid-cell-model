"""Follow an added matrix 2-oxoglutaramate pulse into competing TMLHE and GPT2.

One C5 skeleton enters shared alpha-ketoglutarate per ammonium released.
GPT2 transfers the nitrogen of matrix alanine from cluster assembly to that
skeleton and supplies C3 pyruvate to the existing oxidation route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs import expression_sources
from runs.contributions.l01_niaufx import ala
from runs.contributions.l03_ears2 import glutamate
from runs.contributions.l03_pdk4 import substrate as pyruvate
from runs.contributions.l10_idh3 import alpha_ketoglutarate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class OmegaAmidase(Component):
    source = (
        "Q9NQR4 rows 705179 IDA and 705188 HTP. Assume mitochondrial "
        "activity resides in matrix. PMC3406660 assayed human NIT2 with "
        "open-chain substrate at pH 8.5. PMC3412270 reports ~0.3% open "
        "under physiological conditions. Borrow that equilibrium fraction "
        "with fast interconversion, uncertain in matrix. Illustrative "
        "100/(U T) for open form gives 0.3/T at unit enzyme, resolving "
        "partial hydrolysis over 4 T. Water and proton balance implicit."
    )
    enzyme: Stock = reads_amount(U)
    kgm: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    ammonium: Stock = reads_amount(U)
    accessible = parameter(0.003, nonnegative=True)
    hydrolysis = parameter(100 / (U * T), nonnegative=True)
    cleave = cycle(rate=hydrolysis * enzyme * accessible * kgm,
                   per_cycle=[spend(1, kgm), form(1, keto), form(1, ammonium)], publish_extent=True)


class MatrixAlanineTransfer(Component):
    source = (
        "UniProt Q8TD30 GPT2 EC 2.6.1.2. Assume PLP-loaded enzyme and "
        "net forward flux during an alanine pulse with downstream product "
        "use. Ignore reverse transfer outside this regime. At unit enzyme "
        "and alanine choose 0.5/T comparable to l03_tmlhe, sharing twice "
        "their summed unit demand."
    )
    enzyme: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    alanine: Stock = reads_amount(U)
    pyruvate: Stock = reads_amount(U)
    glutamate: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(keto, capacity=ceiling * keto, grant=proportional)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    transfer = cycle(
        rate=activity * enzyme * keto * alanine,
        per_cycle=[spend(1, keto), spend(1, alanine), form(1, pyruvate), form(1, glutamate)],
        publish_extent=True,
    )


nit2 = cell.stock(matrix, "active_nit2", U)
gpt2 = cell.stock(matrix, "active_gpt2", U)
kgm = cell.stock(matrix, "total_oxoglutaramate", U)
ammonium = cell.stock(matrix, "ammonium", U)
amidase = OmegaAmidase(enzyme=nit2, kgm=kgm, keto=alpha_ketoglutarate, ammonium=ammonium)
transaminase = MatrixAlanineTransfer(enzyme=gpt2, keto=alpha_ketoglutarate, alanine=ala,
                                    pyruvate=pyruvate, glutamate=glutamate)
parts: tuple[Component, ...] = (
    amidase, transaminase,
    synthesis(nit2, 0.05 * U / T, source="Assume effective matrix arrival balancing 1 U NIT2."),
    degradation(nit2, 0.05 / T, source="Assume 20 T lifetime for active NIT2."),
    synthesis(gpt2, 0.05 * U / T, source="Assume effective arrival balancing 1 U holo GPT2."),
    degradation(gpt2, 0.05 / T, source="Assume 20 T lifetime for active GPT2."),
)
start: dict[Stock, Quantity] = {nit2: 1 * U, gpt2: 1 * U, kgm: 0 * U, ammonium: 0 * U}


# GPT2 (UniProt Q8TD30, RHEA:19453) supplies the matrix pool read by MatrixAlanineTransfer.
# Import the chain before a separate matrix maturation step. Direct one chain to the free
# pool before assembly of 2 copies. Only the assembled pool supplies activity.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "GPT2", gpt2, route="matrix_folding", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
