"""Hepatic peroxisome pulse. Vary C6 input at fixed NUDT7 to follow
remaining free CoA and ACAA1 thiolysis. Share both free-CoA cleavage
products with NUDT19 but keep the renal enzyme off in this context.
Use a distinct C6 pool to preserve CROT's C8 and mitochondrial pools.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_nudt19 import RenalCoaHydrolase, plain, pap
from runs.contributions.l08_acot4 import coa, peroxisome
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class HepaticCoaHydrolase(RenalCoaHydrolase):
    source = (
        "P0C024 RHEA:49980 R-HSA-6809354 hexanoyl-CoA. PMC5857999 "
        "murine Nudt7 and Nudt19 comparison supports free CoA cleavage. "
        "Assume common 1 U competition scale and 1/T turnover as a "
        "matched isoform comparison. Each produces one PAP. Preserve "
        "the C6 thioester on its phosphopantetheine. Buffer Mg, H+ and water."
    )


active, donor, ester = (cell.stock(peroxisome, name, U) for name in
                        ("active_nudt7", "hexanoyl_coa", "hexanoyl_phosphopantetheine"))
parts: tuple[Component, ...] = (
    synthesis(active, 0 * U/T, source="Optional peroxisomal hepatic NUDT7 arrival."),
    degradation(active, 0.05/T, source="Borrow 20 T NUDT19 lifetime."),
    HepaticCoaHydrolase(enzyme=active, free=coa, acyl=donor, plain=plain, ester=ester, pap=pap),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, donor, ester)}
