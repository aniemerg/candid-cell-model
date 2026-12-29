"""MAR04107 RHEA:18782. Compare acetylcarnitine formation with
and without MLYCD at fixed peroxisomal malonyl-CoA. Each C3 yields
a C2 acetyl unit and one CO2, retaining CoA locally through CRAT.
No withdrawal from cytosolic FASN or mitochondrial MCAT substrate.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l05_catalase import peroxisome
from runs.contributions.l06_phyh import carbon
from runs.contributions.l08_acot4 import acetyl
from runs.contributions.l10_mlycd import BulkMalonylDecarboxylation
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LocalDecarboxylation(BulkMalonylDecarboxylation):
    source = (
        "O95822 suggests odd-chain dicarboxylate shortening as source. "
        "Represent its endpoint by a finite local pulse. PMID 10417274 "
        "rat liver fractionation supports peroxisomal activity. Borrow "
        "human recombinant midpoint 4.25 U at assumed 100 µM/U from "
        "l10_mlycd and 1/T turnover with buffered H+. No inference of "
        "local abundance or lifetime from bulk hepatocyte measurements."
    )


active = cell.stock(peroxisome, "peroxisomal_mlycd_sites", U)
malonyl = cell.stock(peroxisome, "malonyl_coa", U)
parts: tuple[Component, ...] = (
    LocalDecarboxylation(sites=active, extender=malonyl, acetyl=acetyl, carbon=carbon),
    synthesis(active, 0 * U / T, source="Optional mature peroxisomal cohort only."),
    degradation(active, 0.05 / T, source="Assume cytosolic MLYCD 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, malonyl: 0 * U}
