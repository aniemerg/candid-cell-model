"""R-HSA-6792572, DBT member. LIPT1 loads the lipoyl arm of new BCKDH.

Supply apo BCKDH units and compare ketoisocaproate oxidation in l05_dbt
at different lipoyl-GCSH supply from LIAS and DLD. Each loading takes
one lipoyl group from the GCSH donor that GLDC, PDC repair in l03_lipt1
and OADH loading in l03_dlst_maturation also use, returns one apo GCSH
to LIPT2, and turns one apo unit into one active BCKDH. So branched
chain oxidation now competes with glycine cleavage for the donor.

The effective supply of active BCKDH in l05_dbt already absorbs
lipoylation of the constitutive cohort. This apo cohort is additional
and starts empty. To make all new BCKDH depend on LIPT1, move that
supply rate to the apo stock here. The DLST half of the event is in
l03_dlst_maturation. Implemented and parse-checked only. Not run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_lipt1 import LipoylTransfer, active as lipt1, apo, oxidized as donor
from runs.contributions.l05_dbt import active as bckdh
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DBTLoading(LipoylTransfer):
    source = (
        "Reactome R-HSA-6792572, Q9Y234 with P11182. Cao et al. 2018 "
        "(PMID 29987032): human LIPT1 transfers lipoyl groups from "
        "GCSH to E2 lipoyl domains. Tort et al. 2014 Hum Mol Genet "
        "23:1907 (PMID 24256811), patient fibroblasts: LIPT1 is "
        "required for lipoylation and activation of 2-ketoacid "
        "dehydrogenases while the H protein stays lipoylated. Their "
        "direct evidence is for the PDH and KGDH E2. Transfer to the "
        "BCKDH E2 follows the Reactome event and is assumed here. "
        "Borrowed: the l03_lipt1 dilute 1/(U² T) transfer. "
        "Assumed: one functional lipoyl domain per counted BCKDH unit, "
        "E1 and E3 already assembled, and no delipoylation of BCKDH."
    )


vacant = cell.stock(matrix, "bckdh_apo_dbt", U)
parts: tuple[Component, ...] = (
    DBTLoading(enzyme=lipt1, donor=donor, unloaded=apo, vacant=vacant,
               competent=bckdh).named("l10_lipt1_dbt_loading"),
    Access(pool=vacant).named("l10_bckdh_apo_dbt_access"),
    synthesis(vacant, 0 * U / T, source="Optional apo BCKDH cohort. Lumps import and core assembly."),
    degradation(vacant, 0.1 / T, source="Borrow the l05_dbt 10 T lifetime for unloaded units."),
)
start: dict[Stock, Quantity] = {vacant: 0 * U}
