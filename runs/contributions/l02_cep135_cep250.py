"""UPB-Q66GS9-Q9BV73. CEP135 is the platform that puts C-NAP1 on the
proximal end, so CEP135 there sets how much anchor the linker has.

PMID 18851962 (cultured human cells, siRNA depletion and ectopic
mutant expression): CEP135 and C-NAP1 interact at the centriole;
depleting CEP135, or expressing CEP135 mutants, lowers centrosomal
C-NAP1 and causes premature centrosome splitting. The authors
propose CEP135 as a platform protein for C-NAP1. PMID 27477386 is
the microtubule-binding structure of the CEP135 N-terminus and adds
no affinity for this contact.

Coded here: one soluble C-NAP1 docks on one unmasked mature CEP135
contact of l01_cep250 and forms the mature_cep135_cep250 anchor that
module already releases through two NEK2 marks. So the anchor is no
longer only a preloaded cohort: supplying platform and soluble
C-NAP1 builds it, and less platform means less anchor, fewer
proximal rootletin joints in l12_crocc and an earlier loss of the
linker. NEK2-released platforms can be occupied again, while
released C-NAP1 keeps its two marks and does not rebind, as that
module assumes for the mitotic pulse.

The contact is a mature proximal site, distinct from the soluble
CEP135 sets that build daughters in l01_cep135. LRRC45 in
l12_lrrc45 is a separate linker pool and is not attached here.
Centrosome splitting itself is not a stock. Copies and lifetimes
for either protein at this site were not found: unknown, not zero.
Both inputs are absent by default.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_cep250 import exposed, tether
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PlatformDocking(SkaPairing):
    source = (
        "PMID 18851962, direction only. Assume one C-NAP1 per mature "
        "CEP135 contact and the 1/(U T) encounter l01_cep135 uses for "
        "its own contacts. Assume a 20 T anchor residence apart from "
        "NEK2, ten times the 2 T kinase residence, standing for "
        "exchange the study does not measure. No affinity reported."
    )


soluble = cell.stock(cytosol, "soluble_cep250", U)
# Soluble C-NAP1 now has a third draw beside direct docking and its own
# loss: l02b_pcm1_cep250 loads it onto a pericentriolar PCM1 satellite
# (PMID 15659651). It gets the one finite proportional ceiling of its
# owner, so the two delivery routes and loss share it.
parts: tuple[Component, ...] = (
    Access(pool=soluble).named("l02_soluble_cep250_access"),
    PlatformDocking(first=exposed, second=soluble, pair=tether,
                    off=0.05 / T).named("l02_cep135_cep250_docking"),
    synthesis(soluble, 0 * U / T, source="Conditional soluble C-NAP1 cohort. Assumed."),
    degradation(soluble, 0.05 / T, source="Assume a 20 T soluble lifetime, as for free CEP350."),
)
# Count C-NAP1 across soluble, the anchor and every l01_cep250 state.
start: dict[Stock, Quantity] = {soluble: 0 * U}
