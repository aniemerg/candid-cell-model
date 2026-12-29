"""O00459. Compare equal total p85 beta with two p110 alpha
inputs. Follow TNS2 access to IRS1, PIP3 delivery and AKT. A free
regulatory subunit can occupy a phosphosite without lipid kinase
activity. Each assembled product enters the shared class IA pool
and can be recruited to other receptors. Count p85 beta by assembly
extent after mixing. Replace an equal background PI3K cohort for
an isoform comparison.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l01_tns2 import marked, free, EffectorBinding
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BetaAssembly(Component):
    source = (
        "PMID 30442661 mouse fibroblast p85 beta excess about 20%, "
        "p110 alpha and beta associations supported. Select alpha. "
        "Assume 1 T pairing at unit partner, assembled pairs stable "
        "as in l12_pdgfra over short pulse. Human hepatocyte total "
        "8470 PIK3R2 copies (PMID 35579278) cannot set free fraction."
    )
    regulatory: Stock = reads_amount(U)
    catalytic: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    pair = cycle(rate=association * regulatory * catalytic,
                 per_cycle=[move(1, regulatory, assembled), spend(1, catalytic)], publish_extent=True)


class BetaOccupancy(EffectorBinding):
    source = (
        "PMC85068 IRS1 association with p85 beta. Assume unpaired "
        "protein recognizes accessible IRS1 pY612 and shields it with "
        "the same 1/(U T) capture and 2 T dwell as assembled PI3K. "
        "No p110 loading until dissociation."
    )


beta, alpha, held = states = tuple(cell.stock(cytosol, key, U) for key in (
    "free_p85_beta", "free_p110_alpha", "irs1_py612_unpaired_p85_beta",
))
parts: tuple[Component, ...] = (
    BetaAssembly(regulatory=beta, catalytic=alpha, assembled=free).named("pik3r2_betaassembly"),
    BetaOccupancy(site=marked, free=beta, bound=held),
    *(part for s, name in ((beta, "p85_beta"), (alpha, "p110_alpha")) for part in (
        Access(pool=s).named(name + "_access"),
        synthesis(s, 0 * U / T, source="Optional unassembled cohort."),
        degradation(s, 0.1 / T, source="Assume 10 T free lifetime, protect bound forms."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
