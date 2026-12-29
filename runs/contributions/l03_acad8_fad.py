"""R-HSA-70856 ACAD8 tetramer with FAD. Couple flavin loading to matrix FAD.

Reactome complex R-HSA-70856 in R-HSA-70895: four ACAD8 Q9UKU7
chains, each with one FAD, mitochondrial matrix. PMID 14752098
(human isobutyryl-CoA dehydrogenase crystal structure): a
homotetramer with one noncovalent FAD per subunit at the substrate
pocket. l03_acad8 already runs isobutyryl-CoA oxidation on
FAD-loaded sites and passes the electrons to ETF. Its one supply of
loaded sites absorbed flavin loading, so ACAD8 never drew on FAD.

Here a separate cohort of newly imported apo sites takes one FAD
each from the matrix pool that SLC25A32 fills, and only then joins
the active sites. That pool is shared with SDHA flavinylation, ETF,
ETFDH, FDXR, D2HGDH, PRODH2 and IVD, so loading ACAD8 competes
with them and low FAD delays valine catabolism from this cohort,
its draw on oxidized ETF and methacrylyl-CoA supply to HIBCH. The
FAD stays bound through catalysis. LONP1 capture in l03_lon_acad8
retires loaded sites and does not return FAD, as stated there.
Sites are counted singly, as in l03_acad8. Tetramer closure is
not rate limiting here.

The background supply of loaded sites in l03_acad8 is kept, as
for the other flavoenzyme cohorts, so the default cell is
unchanged. The apo cohort starts empty and is not a LONP1 client
here, an omission. Niu PMID 35579278 EV2 Tab3 row 10009: 1.06e5
ACAD8 copies per hepatocyte, one FAD each at full loading, not
mapped to U. Mathieson PMID 29449567 Data 2 row 43 already sets
the loss in l03_acad8. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_acad8 import active
from runs.contributions.l03_etfdh import EtfdhFad
from runs.contributions.l03_slc25a32 import inside
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class Acad8FlavinLoading(EtfdhFad):
    source = (
        "Assumed. One T encounter at unit FAD and unit apo site, the "
        "slope used for ETFDH and FDXR. One oxidized flavin retained "
        "per site. No measured loading rate."
    )


apo = cell.stock(matrix, "apo_acad8_site", U)
parts: tuple[Component, ...] = (
    Acad8FlavinLoading(precursor=apo, flavin=inside, bound=active).named("l03b_acad8_fad_loading"),
)
# Matrix FAD keeps its policy in l03_sdha. Illustrative: supply one U
# of apo sites at fixed isobutyryl-CoA and vary riboflavin input, then
# compare HIBCH supply with IVD and SDHA loading.
start: dict[Stock, Quantity] = {apo: 0 * U}
