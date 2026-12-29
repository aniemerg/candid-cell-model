"""Human-GEM MAR03765 already runs in l03_bcat2 through
the PLP and PMP forms. Its matrix ketoisocaproate does not
need the implicit cytosolic uptake in l05_dbt. Use the same
BCKDH pool, including BCKDK regulation, for either source.
"""

from cellmodel import Component, Quantity, Stock
from runs.contributions import l05_dbt as dbt
from runs.contributions.l03_bcat2 import kic


class MatrixLeucineOxidation(dbt.BranchedChainOxidation):
    source = (
        "P11182. Borrow the dilute 0.5/(U³ T) DBT oxidation "
        "coefficient for locally produced ketoacid. Assume rapid "
        "lipoyl and E3 cycling with buffered ThDP, FAD and protons."
    )


# Count new C6 ketoacid in matrix plus this oxidation extent.
# Each completion returns C1 as CO2 and C5 to the shared isovaleryl
# pool used by IVD and GLYAT. Glutamate formation still needs 2-OG.
parts: tuple[Component, ...] = (
    MatrixLeucineOxidation(active=dbt.active, product=dbt.product, kic=kic,
                           coa=dbt.coa, nad=dbt.nad, nadh=dbt.nadh, co2=dbt.co2),
)
start: dict[Stock, Quantity] = {}
