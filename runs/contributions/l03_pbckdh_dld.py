"""R-HSA-5693120 p-BCKDH. The phosphorylated complex still holds E3.

Reactome complex R-HSA-5693120 in R-HSA-70895: DLD P09622, DBT
P11182, BCKDHA P12694 and BCKDHB P21953 with FAD and thiamine
diphosphate, phosphorylated on E1 alpha. The state itself exists
as bckdh_e1_phosphorylated in l10_bckdk, made by BCKDK and reversed
by PPM1K, and it carries no oxidation of branched-chain keto acids.

What recruiting the limiting subunit does. PMID 15576032 (human E1
structures): Ser292 phosphorylation blocks binding of the DBT lipoyl
domain to E1. Nothing there touches the DBT core that binds E3
(PMID 10745006, CPX-2216). So an inactive complex keeps docking DLD.
l03_dld docked the shared free DLD only on resting active units.
Here phosphorylated units dock it too, in a separate cohort that
supports no arm reoxidation. More BCKDK then withholds DLD from
active BCKDH, the OGDH adaptor in l03_kgd4, new PDC cores in
l03_pdhx, glycine cleavage and oxoadipate units, without any
branched-chain flux in return. PPM1K gives it back within about
one docking residence. That E3 binding is unchanged by
phosphorylation is inferred from the structures. Not measured.

Niu PMID 35579278 EV2 Tab3: DLD 2.34e6 (row 3334), BCKDHB 7.51e5
(row 3787) copies per hepatocyte, as weighed in l03_dld. Mathieson
PMID 29449567 half-lives (DLD 138 to 141 h, BCKDHA 125 to 146 h)
are not applied here. DLD loss stays with the free pool in l03_dld.
Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_dld import DldDocking, free
from runs.contributions.l10_bckdk import inactive
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class InactiveDocking(DldDocking):
    source = (
        "Assumed. Same reversible docking as resting active units in "
        "l03_dld: 1 U/T at unit free DLD and unit phosphorylated "
        "complex, mean 1 T docked. Docking exchanges faster than the "
        "kinase switch, so DLD is not carried across with a unit when "
        "it is phosphorylated or restored. No site limit."
    )


held = cell.stock(matrix, "phospho_bckdh_docked_dld", U)
parts: tuple[Component, ...] = (
    InactiveDocking(free=free, core=inactive, docked=held).named("l03b_dld_phospho_bckdh_docking"),
)
# Free DLD keeps its policy in l03_dld. Illustrative: raise BCKDK at
# fixed DLD supply and compare this cohort with OGDH dithiol arms and
# NADH from 2-oxoglutarate. Total DLD gains this one docked cohort.
start: dict[Stock, Quantity] = {held: 0 * U}
